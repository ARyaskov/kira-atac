//! Collect complete cell columns in bounded, ordered batches.
use super::*;
use crate::cache::Cache;
use std::collections::HashSet;

#[derive(Clone, Copy, Debug, clap::Args)]
pub struct Blocks {
    /// Maximum cells accumulated before the next ordered CSC append.
    #[arg(long, default_value_t = 1024)]
    pub block_cells: usize,
    /// Upper bound on worker threads for independent cell ranges.
    #[arg(long, default_value_t = 1)]
    pub threads: usize,
}
impl Default for Blocks {
    fn default() -> Self {
        Self {
            block_cells: 1024,
            threads: 1,
        }
    }
}
type Column = Vec<(u32, u64)>;
type Accumulator = HashMap<u32, u64>;

fn add(
    column: &mut Accumulator,
    options: &MatrixOptions,
    f: FragmentRef<'_>,
    row: usize,
    start: u64,
    end: u64,
) -> Result<()> {
    let amount = contribution(options.counting, f, start, end);
    if amount == 0 {
        return Ok(());
    }
    let entry = column
        .entry(u32::try_from(row).map_err(numeric_error)?)
        .or_default();
    if options.counting == CountingStrategy::Binary {
        *entry = 1;
        return Ok(());
    }
    let scale = if options.weight_by_support {
        f.support
    } else {
        1
    };
    checked_add(
        entry,
        amount
            .checked_mul(scale)
            .ok_or_else(|| Error::Invalid("weighted count overflow".into()))?,
    )
}

fn visit_columns(
    cache: &Cache,
    nrows: usize,
    keep: Option<&HashSet<String>>,
    blocks: Blocks,
    hit: impl Fn(&mut Accumulator, FragmentRef<'_>) -> Result<()> + Sync,
    mut emit: impl FnMut(&str, Column) -> Result<()>,
) -> Result<()> {
    if blocks.block_cells == 0 || blocks.threads == 0 || blocks.threads > 256 {
        return Err(Error::Invalid(
            "expected positive cell block size and 1 to 256 threads".into(),
        ));
    }
    if nrows > u32::MAX as usize {
        return Err(Error::Invalid("feature axis exceeds u32 capacity".into()));
    }
    let names = cache.barcode_names();
    for (block, labels) in names.chunks(blocks.block_cells).enumerate() {
        crate::resources::check_rss()?;
        let first = block * blocks.block_cells;
        let work = |start: usize, end: usize| -> Result<Vec<(usize, Column)>> {
            let mut accumulator = Accumulator::new();
            let mut columns = Vec::new();
            for (id, barcode) in names.iter().enumerate().take(end).skip(start) {
                if keep.is_some_and(|set| !set.contains(barcode)) {
                    continue;
                }
                for f in cache.by_cell_id(id) {
                    hit(&mut accumulator, f)?;
                }
                let mut column: Column = accumulator.drain().collect();
                column.sort_unstable_by_key(|entry| entry.0);
                columns.push((id, column));
            }
            Ok(columns)
        };
        let mut append = |columns: Vec<(usize, Column)>| -> Result<()> {
            for (id, column) in columns {
                emit(&names[id], column)?;
            }
            Ok(())
        };
        if blocks.threads == 1 || labels.len() == 1 {
            append(work(first, first + labels.len())?)?;
        } else {
            std::thread::scope(|scope| -> Result<()> {
                let step = labels.len().div_ceil(blocks.threads);
                let mut jobs = Vec::new();
                for start in (first..first + labels.len()).step_by(step) {
                    let work = &work;
                    jobs.push(std::thread::Builder::new().spawn_scoped(scope, move || {
                        work(start, (start + step).min(first + labels.len()))
                    })?);
                }
                for job in jobs {
                    append(
                        job.join()
                            .map_err(|_| Error::Invalid("cell worker panicked".into()))??,
                    )?;
                }
                Ok(())
            })?;
        }
    }
    Ok(())
}
fn collect(
    cache: &Cache,
    nrows: usize,
    keep: Option<&HashSet<String>>,
    blocks: Blocks,
    hit: impl Fn(&mut Accumulator, FragmentRef<'_>) -> Result<()> + Sync,
) -> Result<(Csc<u64>, Vec<String>)> {
    let (mut offsets, mut rows, mut values, mut barcodes) =
        (vec![0], Vec::new(), Vec::new(), Vec::new());
    visit_columns(cache, nrows, keep, blocks, hit, |name, column| {
        barcodes.push(name.to_string());
        for (row, value) in column {
            rows.push(row);
            values.push(value);
        }
        offsets.push(rows.len() as u64);
        Ok(())
    })?;
    Ok((
        Csc::new(nrows, barcodes.len(), offsets, rows, values)?,
        barcodes,
    ))
}
/// Build a feature matrix directly from the cache's per-cell posting lists.
pub fn from_cache(
    cache: &Cache,
    features: &[Feature],
    options: &MatrixOptions,
    keep: Option<&HashSet<String>>,
    blocks: Blocks,
) -> Result<AccessibilityMatrix> {
    validate_options(options)?;
    let mut provenance = crate::provenance::Provenance::new(options);
    provenance.source(cache, None)?;
    provenance.deduplication = cache.deduplication();
    validate_labels(features, &[])?;
    let index = FeatureIndex::new(features)?;
    let (counts, barcodes) = collect(cache, features.len(), keep, blocks, |column, f| {
        count_feature(&index, options, column, f)
    })?;
    Ok(AccessibilityMatrix {
        features: features.to_vec(),
        barcodes,
        counts,
        provenance: Some(provenance),
    })
}

fn count_feature(
    index: &FeatureIndex,
    options: &MatrixOptions,
    column: &mut Accumulator,
    f: FragmentRef<'_>,
) -> Result<()> {
    let visitor = |row, start, end| match add(column, options, f, row, start, end) {
        Ok(()) => ControlFlow::Continue(()),
        Err(e) => ControlFlow::Break(e),
    };
    // A body overlap is necessary for all five strategies. Evaluate both endpoints once.
    if let ControlFlow::Break(e) = index.visit(f.contig, f.start, f.end, visitor) {
        return Err(e);
    }
    Ok(())
}

/// Count an unsorted fragment stream using one sparse accumulator per barcode.
/// Identical rows are separate events. No deduplication or cache identity is inferred.
pub fn from_stream(
    records: impl Iterator<Item = Result<Fragment>>,
    features: Vec<Feature>,
    sizes: &[(String, u64)],
    options: &MatrixOptions,
    limits: kira_scio::ReadLimits,
) -> Result<AccessibilityMatrix> {
    validate_options(options)?;
    if features.len() > limits.max_axis_len {
        return Err(Error::Invalid("feature axis exceeds --max-axis".into()));
    }
    let lengths = contig_lengths(sizes)?;
    let index = FeatureIndex::new(&features)?;
    let mut used = HashSet::new();
    let mut columns = HashMap::<String, Accumulator>::new();
    let mut entries = 0;
    for (ordinal, item) in records.enumerate() {
        crate::resources::checkpoint(ordinal)?;
        let row = item?;
        let Some((&chrom, &length)) = lengths.get_key_value(row.contig.as_str()) else {
            return Err(Error::Invalid(
                "fragment contig missing from dictionary".into(),
            ));
        };
        if row.end > length {
            return Err(Error::Invalid("fragment exceeds contig length".into()));
        }
        used.insert(chrom);
        let n = columns.len();
        if n >= limits.max_axis_len && !columns.contains_key(&row.barcode) {
            return Err(Error::Invalid("cell axis exceeds --max-axis".into()));
        }
        let column = match columns.get_mut(&row.barcode) {
            Some(c) => c,
            None => columns.entry(row.barcode.clone()).or_default(),
        };
        let f = FragmentRef::from(&row);
        validate_fragment(f)?;
        let visitor = |id, start, end| {
            let before = column.len();
            if let Err(e) = add(column, options, f, id, start, end) {
                return ControlFlow::Break(e);
            }
            entries += column.len() - before;
            if entries > limits.max_entries {
                return ControlFlow::Break(Error::Invalid(
                    "sparse count exceeds --max-entries".into(),
                ));
            }
            ControlFlow::Continue(())
        };
        if let ControlFlow::Break(e) = index.visit(chrom, f.start, f.end, visitor) {
            return Err(e);
        }
    }
    if !features.iter().any(|f| used.contains(f.contig.as_str())) {
        return Err(Error::Invalid(
            "no shared fragment and feature contigs".into(),
        ));
    }
    drop(index);
    let mut columns = columns.into_iter().collect::<Vec<_>>();
    columns.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    let mut names = Vec::with_capacity(columns.len());
    let mut offsets = vec![0];
    let mut rows = Vec::with_capacity(entries);
    let mut values = Vec::with_capacity(entries);
    for (name, column) in columns {
        names.push(name);
        let mut items = column.into_iter().collect::<Vec<_>>();
        items.sort_unstable_by_key(|item| item.0);
        for (id, count) in items {
            rows.push(id);
            values.push(count);
        }
        offsets.push(rows.len() as u64);
    }
    let mut matrix = AccessibilityMatrix::from_compact(features, names, offsets, rows, values)?;
    let mut context = crate::provenance::Provenance::new(options);
    context.sizes_sha256 = Some(
        crate::reference::Identity::new(sizes, None)?
            .sizes()
            .to_owned(),
    );
    matrix.provenance = Some(context);
    Ok(matrix)
}

/// Staged Matrix Market body. Only the current ordered block and axis labels are resident.
pub struct MatrixSpool<'a> {
    features: &'a [Feature],
    barcodes: Vec<String>,
    body: DiskBody,
    provenance: crate::provenance::Provenance,
}
struct DiskBody {
    body: File,
    nnz: u64,
    nrows: usize,
}
impl DiskBody {
    fn write(&self, ncols: usize, mut writer: impl Write) -> Result<()> {
        use std::io::Seek;
        writeln!(writer, "%%MatrixMarket matrix coordinate integer general")?;
        writeln!(writer, "{} {} {}", self.nrows, ncols, self.nnz)?;
        let mut body = &self.body;
        body.rewind()?;
        std::io::copy(&mut body, &mut writer)?;
        writer.flush()?;
        Ok(())
    }
}
impl MatrixSpool<'_> {
    pub fn write_matrix_market(&self, writer: impl Write) -> Result<()> {
        self.body.write(self.barcodes.len(), writer)
    }
    pub fn write_mex(&self, dir: &Path) -> Result<()> {
        write_mex_bundle(
            self.features,
            &self.barcodes,
            dir,
            |w| self.write_matrix_market(w),
            |path| {
                crate::provenance::write(
                    path,
                    self.features,
                    &self.barcodes,
                    "raw_counts",
                    Some(&self.provenance),
                )
            },
        )
    }
}

#[derive(Clone, Copy)]
pub struct SpoolOptions {
    pub blocks: Blocks,
    pub max_bytes: u64,
}
impl From<Blocks> for SpoolOptions {
    fn from(blocks: Blocks) -> Self {
        Self {
            blocks,
            max_bytes: u64::MAX,
        }
    }
}
struct LimitedBody<'a> {
    body: &'a mut File,
    remaining: u64,
}
impl Write for LimitedBody<'_> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        crate::resources::charge(bytes.len() as u64)?;
        if bytes.len() as u64 > self.remaining {
            return Err(std::io::Error::other(
                "matrix spool exceeds --max-spool-bytes",
            ));
        }
        let n = self.body.write(bytes)?;
        self.remaining -= n as u64;
        Ok(n)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.body.flush()
    }
}

pub fn spool_features<'a>(
    cache: &Cache,
    features: &'a [Feature],
    options: &MatrixOptions,
    keep: Option<&HashSet<String>>,
    blocks: impl Into<SpoolOptions>,
    sizes: Option<&[(String, u64)]>,
    deduplication: crate::provenance::Deduplication,
) -> Result<MatrixSpool<'a>> {
    validate_options(options)?;
    validate_labels(features, &[])?;
    let mut provenance = crate::provenance::Provenance::new(options);
    provenance.source(cache, sizes)?;
    provenance.deduplication = cache.resolved_deduplication(deduplication)?;
    let index = FeatureIndex::new(features)?;
    let (body, barcodes) = spool(cache, features.len(), keep, blocks.into(), |column, f| {
        count_feature(&index, options, column, f)
    })?;
    Ok(MatrixSpool {
        features,
        barcodes,
        body,
        provenance,
    })
}

fn spool(
    cache: &Cache,
    nrows: usize,
    keep: Option<&HashSet<String>>,
    budget: SpoolOptions,
    hit: impl Fn(&mut Accumulator, FragmentRef<'_>) -> Result<()> + Sync,
) -> Result<(DiskBody, Vec<String>)> {
    let mut barcodes = Vec::new();
    let mut nnz = 0u64;
    let mut body = tempfile::tempfile()?;
    let mut writer = BufWriter::new(LimitedBody {
        body: &mut body,
        remaining: budget.max_bytes,
    });
    visit_columns(cache, nrows, keep, budget.blocks, hit, |name, column| {
        barcodes.push(name.to_string());
        checked_add(&mut nnz, column.len() as u64)?;
        for (row, value) in column {
            writeln!(
                writer,
                "{} {} {}",
                u64::from(row) + 1,
                barcodes.len(),
                value
            )?;
        }
        Ok(())
    })?;
    writer.flush()?;
    drop(writer);
    Ok((DiskBody { body, nnz, nrows }, barcodes))
}

enum TileCounts {
    Resident(Csc<u64>),
    Spilled(DiskBody),
}
/// Compact tile axis. Only the current exported label needs string storage.
pub struct TileMatrix<'a> {
    sizes: &'a [(String, u64)],
    width: u64,
    counts: TileCounts,
    barcodes: Vec<String>,
    provenance: crate::provenance::Provenance,
}

impl TileMatrix<'_> {
    fn features(&self) -> impl Iterator<Item = Feature> + '_ {
        self.sizes.iter().flat_map(move |(contig, n)| {
            (0..n.div_ceil(self.width)).map(move |i| {
                let start = i * self.width;
                let end = start.saturating_add(self.width).min(*n);
                Feature {
                    id: format!("{contig}:{start}-{end}"),
                    contig: contig.clone(),
                    start,
                    end,
                }
            })
        })
    }
    pub fn write_matrix_market(&self, writer: impl Write) -> Result<()> {
        match &self.counts {
            TileCounts::Resident(data) => write_counts(data.view(), writer),
            TileCounts::Spilled(body) => body.write(self.barcodes.len(), writer),
        }
    }
    pub fn write_mex(&self, dir: &Path) -> Result<()> {
        write_mex_bundle(
            self.features(),
            &self.barcodes,
            dir,
            |writer| self.write_matrix_market(writer),
            |path| {
                crate::provenance::write(
                    path,
                    self.features(),
                    &self.barcodes,
                    "raw_counts",
                    Some(&self.provenance),
                )
            },
        )
    }
}

pub fn tiles_from_cache<'a>(
    cache: &Cache,
    sizes: &'a [(String, u64)],
    width: u64,
    options: &MatrixOptions,
    blocks: Blocks,
    deduplication: crate::provenance::Deduplication,
) -> Result<TileMatrix<'a>> {
    tiles(cache, sizes, width, options, blocks, deduplication, None)
}
pub fn spool_tiles<'a>(
    cache: &Cache,
    sizes: &'a [(String, u64)],
    width: u64,
    options: &MatrixOptions,
    blocks: impl Into<SpoolOptions>,
    deduplication: crate::provenance::Deduplication,
) -> Result<TileMatrix<'a>> {
    let budget = blocks.into();
    tiles(
        cache,
        sizes,
        width,
        options,
        budget.blocks,
        deduplication,
        Some(budget.max_bytes),
    )
}
fn tiles<'a>(
    cache: &Cache,
    sizes: &'a [(String, u64)],
    width: u64,
    options: &MatrixOptions,
    blocks: Blocks,
    deduplication: crate::provenance::Deduplication,
    spill: Option<u64>,
) -> Result<TileMatrix<'a>> {
    validate_options(options)?;
    contig_lengths(sizes)?;
    if width == 0 {
        return Err(Error::Invalid("tile width must be positive".into()));
    }
    let mut offsets = HashMap::new();
    let mut nrows = 0usize;
    for (name, n) in sizes {
        offsets.insert(name.as_str(), (nrows, *n));
        nrows = nrows
            .checked_add(usize::try_from(n.div_ceil(width)).map_err(numeric_error)?)
            .ok_or_else(|| Error::Invalid("tile count overflow".into()))?;
    }
    let mut provenance = crate::provenance::Provenance::new(options);
    provenance.source(cache, Some(sizes))?;
    provenance.deduplication = cache.resolved_deduplication(deduplication)?;
    let hit = |column: &mut Accumulator, f: FragmentRef<'_>| {
        let &(offset, n) = offsets
            .get(f.contig)
            .filter(|(_, n)| *n >= f.end)
            .ok_or_else(|| Error::Invalid("fragment outside tile dictionary".into()))?;
        let first = f.start / width;
        let last = (f.end - 1) / width;
        let mut hit = |i: u64| {
            let start = i * width;
            add(
                column,
                options,
                f,
                offset + i as usize,
                start,
                start.saturating_add(width).min(n),
            )
        };
        match options.counting {
            CountingStrategy::Insertion | CountingStrategy::PairedInsertion => {
                hit(first)?;
                if last != first && options.counting == CountingStrategy::Insertion {
                    hit(last)?;
                }
            }
            _ => {
                for i in first..=last {
                    hit(i)?;
                }
            }
        }
        Ok(())
    };
    let (counts, barcodes) = if let Some(max_bytes) = spill {
        let (body, cells) = spool(cache, nrows, None, SpoolOptions { blocks, max_bytes }, hit)?;
        (TileCounts::Spilled(body), cells)
    } else {
        let (counts, cells) = collect(cache, nrows, None, blocks, hit)?;
        (TileCounts::Resident(counts), cells)
    };
    Ok(TileMatrix {
        sizes,
        width,
        counts,
        barcodes,
        provenance,
    })
}
