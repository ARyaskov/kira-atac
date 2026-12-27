//! Exact sparse accessibility counts with a feature-by-cell biological orientation.

mod blocked;
pub use blocked::{
    Blocks, MatrixSpool, SpoolOptions, from_cache, from_stream, spool_features, spool_tiles,
    tiles_from_cache,
};
use std::collections::{BTreeSet, HashMap};
use std::fs::{self, File};
use std::io::{BufRead, BufWriter, Write};
use std::ops::ControlFlow;
use std::path::Path;
use std::str::FromStr;

use flate2::{Compression, write::GzEncoder};

use crate::cache::FragmentRef;
use crate::fragment::{CoordinateState, Fragment};
use crate::{Error, Result};

/// A named, nonempty, zero-based half-open region.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Feature {
    pub id: String,
    pub contig: String,
    pub start: u64,
    pub end: u64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum CountingStrategy {
    Fragment,
    Insertion,
    PairedInsertion,
    Coverage,
    Binary,
}

impl FromStr for CountingStrategy {
    type Err = Error;

    fn from_str(value: &str) -> Result<Self> {
        match value {
            "fragment" => Ok(Self::Fragment),
            "insertion" => Ok(Self::Insertion),
            "paired-insertion" => Ok(Self::PairedInsertion),
            "coverage" => Ok(Self::Coverage),
            "binary" => Ok(Self::Binary),
            _ => Err(Error::Invalid(format!(
                "unknown counting strategy: {value}"
            ))),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct MatrixOptions {
    pub counting: CountingStrategy,
    pub weight_by_support: bool,
    pub coordinates: CoordinateState,
}

use kira_matrix::{Layout, Shape, SparseMatrix, SparseView, Value};
use std::sync::OnceLock;

pub(crate) fn numeric_error(error: impl std::fmt::Display) -> Error {
    Error::Invalid(format!("sparse matrix: {error}"))
}

/// The compatibility accessors allocate only when an older consumer requests usize slices.
#[derive(Debug)]
pub(crate) struct Csc<T> {
    matrix: SparseMatrix<T>,
    offsets: OnceLock<Vec<usize>>,
    rows: OnceLock<Vec<usize>>,
}

impl<T: Value> Csc<T> {
    pub(crate) fn new(
        nrows: usize,
        ncols: usize,
        offsets: Vec<u64>,
        rows: Vec<u32>,
        values: Vec<T>,
    ) -> Result<Self> {
        let matrix = SparseMatrix::new(
            Shape::new(nrows as u64, ncols as u64),
            Layout::Csc,
            offsets,
            rows,
            values,
        )
        .map_err(numeric_error)?;
        Ok(Self {
            matrix,
            offsets: OnceLock::new(),
            rows: OnceLock::new(),
        })
    }
    pub(crate) fn view(&self) -> SparseView<'_, T> {
        self.matrix.view()
    }
    pub(crate) fn offsets(&self) -> &[usize] {
        self.offsets
            .get_or_init(|| self.view().indptr().iter().map(|&i| i as usize).collect())
    }
    pub(crate) fn rows(&self) -> &[usize] {
        self.rows
            .get_or_init(|| self.view().indices().iter().map(|&i| i as usize).collect())
    }
}

#[derive(Debug)]
pub struct AccessibilityMatrix {
    features: Vec<Feature>,
    barcodes: Vec<String>,
    counts: Csc<u64>,
    pub(crate) provenance: Option<crate::provenance::Provenance>,
}

impl PartialEq for AccessibilityMatrix {
    fn eq(&self, other: &Self) -> bool {
        self.features == other.features
            && self.barcodes == other.barcodes
            && self.view().indptr() == other.view().indptr()
            && self.view().indices() == other.view().indices()
            && self.values() == other.values()
    }
}
impl Eq for AccessibilityMatrix {}

impl AccessibilityMatrix {
    #[cfg(test)]
    pub(crate) fn from_csc(
        features: Vec<Feature>,
        barcodes: Vec<String>,
        column_offsets: Vec<usize>,
        row_indices: Vec<usize>,
        values: Vec<u64>,
    ) -> Result<Self> {
        let rows = row_indices
            .into_iter()
            .map(|row| u32::try_from(row).map_err(numeric_error))
            .collect::<Result<_>>()?;
        Self::from_compact(
            features,
            barcodes,
            column_offsets.into_iter().map(|i| i as u64).collect(),
            rows,
            values,
        )
    }

    pub(crate) fn from_compact(
        features: Vec<Feature>,
        barcodes: Vec<String>,
        offsets: Vec<u64>,
        rows: Vec<u32>,
        values: Vec<u64>,
    ) -> Result<Self> {
        validate_labels(&features, &barcodes)?;
        if values.contains(&0) {
            return Err(Error::Invalid(
                "CSC contains an explicit zero integer count".into(),
            ));
        }
        let counts = Csc::new(features.len(), barcodes.len(), offsets, rows, values)?;
        Ok(Self {
            features,
            barcodes,
            counts,
            provenance: None,
        })
    }

    pub fn provenance(&self) -> Option<&crate::provenance::Provenance> {
        self.provenance.as_ref()
    }

    pub fn with_source(
        mut self,
        cache: &crate::cache::Cache,
        sizes: Option<&[(String, u64)]>,
        deduplication: crate::provenance::Deduplication,
    ) -> Result<Self> {
        let p = self
            .provenance
            .as_mut()
            .ok_or_else(|| Error::Invalid("unknown counting units".into()))?;
        p.source(cache, sizes)?;
        p.deduplication = cache.resolved_deduplication(deduplication)?;
        Ok(self)
    }

    /// Borrow the canonical features-by-cells CSC without widening indices.
    pub fn view(&self) -> SparseView<'_, u64> {
        self.counts.view()
    }

    pub fn features(&self) -> &[Feature] {
        &self.features
    }

    pub fn barcodes(&self) -> &[String] {
        &self.barcodes
    }

    #[cfg(test)]
    pub(crate) fn widened_indices(&self) -> bool {
        self.counts.rows.get().is_some() || self.counts.offsets.get().is_some()
    }

    pub fn column_offsets(&self) -> &[usize] {
        self.counts.offsets()
    }

    pub fn row_indices(&self) -> &[usize] {
        self.counts.rows()
    }

    pub fn values(&self) -> &[u64] {
        self.view().data()
    }

    /// Write a one-based Matrix Market integer coordinate matrix.
    pub fn write_matrix_market(&self, writer: impl Write) -> Result<()> {
        write_counts(self.view(), writer)
    }

    /// Write a new MEX directory with peak coordinates and an explicit Peaks
    /// feature type. Each file uses the same unfiltered row/column ordering.
    pub fn write_mex(&self, dir: &Path) -> Result<()> {
        write_mex_bundle(
            &self.features,
            &self.barcodes,
            dir,
            |writer| self.write_matrix_market(writer),
            |path| {
                crate::provenance::write(
                    path,
                    &self.features,
                    &self.barcodes,
                    "raw_counts",
                    self.provenance(),
                )
            },
        )
    }
}

pub(crate) fn validate_labels(features: &[Feature], barcodes: &[String]) -> Result<()> {
    let mut names = BTreeSet::new();
    for feature in features {
        if feature.start >= feature.end
            || !valid_label(&feature.contig)
            || !valid_label(&feature.id)
            || !names.insert(&feature.id)
        {
            return Err(Error::Invalid(format!(
                "invalid or repeated CSC feature: {}",
                feature.id
            )));
        }
    }
    names.clear();
    if barcodes
        .iter()
        .any(|barcode| !valid_label(barcode) || !names.insert(barcode))
    {
        return Err(Error::Invalid("invalid or repeated CSC barcode".into()));
    }
    Ok(())
}

fn write_counts(data: SparseView<'_, u64>, mut writer: impl Write) -> Result<()> {
    writeln!(writer, "%%MatrixMarket matrix coordinate integer general")?;
    writeln!(
        writer,
        "{} {} {}",
        data.shape().rows,
        data.shape().cols,
        data.data().len()
    )?;
    for (cell, range) in data.indptr().windows(2).enumerate() {
        for entry in range[0] as usize..range[1] as usize {
            writeln!(
                writer,
                "{} {} {}",
                u64::from(data.indices()[entry]) + 1,
                cell + 1,
                data.data()[entry]
            )?;
        }
    }
    writer.flush()?;
    Ok(())
}

pub(crate) fn write_mex_bundle(
    features: impl IntoIterator<Item = impl std::borrow::Borrow<Feature>>,
    barcodes: &[String],
    dir: &Path,
    write_matrix: impl FnOnce(&mut dyn Write) -> Result<()>,
    write_metadata: impl FnOnce(&Path) -> Result<()>,
) -> Result<()> {
    let parent = dir
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    match dir.symlink_metadata() {
        Ok(_) => {
            return Err(Error::Invalid(format!(
                "MEX output already exists: {}",
                dir.display()
            )));
        }
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
        Err(error) => return Err(error.into()),
    }
    let staged = tempfile::tempdir_in(parent)?;
    let gzip = |name: &str| -> Result<GzEncoder<BufWriter<File>>> {
        let file = File::create(staged.path().join(name))?;
        Ok(GzEncoder::new(BufWriter::new(file), Compression::default()))
    };

    let mut counts = gzip("matrix.mtx.gz")?;
    write_matrix(&mut counts)?;
    counts.finish()?.flush()?;

    let mut barcode_file = gzip("barcodes.tsv.gz")?;
    for barcode in barcodes {
        writeln!(barcode_file, "{barcode}")?;
    }
    barcode_file.finish()?.flush()?;

    let mut feature_file = gzip("features.tsv.gz")?;
    let mut peaks = BufWriter::new(File::create(staged.path().join("peaks.bed"))?);
    for item in features {
        let feature: &Feature = std::borrow::Borrow::borrow(&item);
        writeln!(feature_file, "{0}\t{0}\tPeaks", feature.id)?;
        writeln!(
            peaks,
            "{}\t{}\t{}",
            feature.contig, feature.start, feature.end
        )?;
    }
    feature_file.finish()?.flush()?;
    peaks.flush()?;
    drop(peaks);
    write_metadata(staged.path())?;
    crate::resources::check_rss()?;
    fs::rename(staged.path(), dir)?;
    Ok(())
}

pub(crate) fn valid_label(value: &str) -> bool {
    !value.is_empty() && !value.chars().any(char::is_control)
}

pub(crate) fn data_lines(reader: impl BufRead) -> impl Iterator<Item = Result<(usize, String)>> {
    reader
        .lines()
        .enumerate()
        .filter_map(|(index, result)| match result {
            Ok(line) if line.is_empty() || line.starts_with('#') => None,
            Ok(line) => Some(Ok((index + 1, line))),
            Err(error) => Some(Err(error.into())),
        })
}

/// Read feature intervals from the first three BED columns. If a nonempty
/// fourth column other than "." is present, it is the stable feature ID.
pub fn read_bed(reader: impl BufRead) -> Result<Vec<Feature>> {
    read_bed_ids(reader, None)
}

pub(crate) fn read_bed_ids(reader: impl BufRead, ids: Option<&[String]>) -> Result<Vec<Feature>> {
    let mut features = Vec::new();
    for result in data_lines(reader) {
        let (line_number, line) = result?;
        let mut columns = line.split('\t');
        let contig = columns.next().unwrap_or_default();
        let (Some(start), Some(end)) = (
            columns.next().and_then(|value| value.parse::<u64>().ok()),
            columns.next().and_then(|value| value.parse::<u64>().ok()),
        ) else {
            return Err(Error::Invalid(format!(
                "invalid BED coordinates at line {line_number}"
            )));
        };
        if !valid_label(contig) || start >= end {
            return Err(Error::Invalid(format!(
                "invalid BED interval at line {line_number}"
            )));
        }
        let assigned = ids.and_then(|names| names.get(features.len()));
        let id = match columns.next() {
            Some(id) if !id.is_empty() && id != "." => {
                if !valid_label(id) || assigned.is_some_and(|name| name != id) {
                    return Err(Error::Invalid(format!(
                        "invalid or conflicting BED name at line {line_number}"
                    )));
                }
                id.to_owned()
            }
            _ => assigned
                .cloned()
                .unwrap_or_else(|| format!("{contig}:{start}-{end}")),
        };
        features.push(Feature {
            id,
            contig: contig.to_owned(),
            start,
            end,
        });
    }
    Ok(features)
}

/// Read a two-column, tab-delimited contig-length dictionary in source order.
pub fn read_genome_sizes(reader: impl BufRead) -> Result<Vec<(String, u64)>> {
    let mut sizes = Vec::new();
    for result in data_lines(reader) {
        let (line_number, line) = result?;
        let Some((contig, length)) = line.split_once('\t') else {
            return Err(Error::Invalid(format!(
                "expected two columns at genome sizes line {line_number}"
            )));
        };
        let length = length.parse().map_err(|_| {
            Error::Invalid(format!("invalid length at genome sizes line {line_number}"))
        })?;
        sizes.push((contig.to_owned(), length));
    }
    contig_lengths(&sizes)?;
    Ok(sizes)
}

pub(crate) fn contig_lengths(sizes: &[(String, u64)]) -> Result<HashMap<&str, u64>> {
    let mut lengths = HashMap::with_capacity(sizes.len());
    for (name, length) in sizes {
        if !valid_label(name) || *length == 0 || lengths.insert(name.as_str(), *length).is_some() {
            return Err(Error::Invalid(format!(
                "invalid or repeated contig in genome sizes: {name}"
            )));
        }
    }
    Ok(lengths)
}

/// Build fixed-width features, including partial terminal bins.
pub fn tiles(sizes: &[(String, u64)], width: u64) -> Result<Vec<Feature>> {
    if width == 0 {
        return Err(Error::Invalid("tile width must be positive".into()));
    }
    contig_lengths(sizes)?;
    let count = sizes.iter().try_fold(0usize, |total, (_, length)| {
        total.checked_add(usize::try_from(length.div_ceil(width)).ok()?)
    });
    let mut features = Vec::new();
    features
        .try_reserve_exact(count.ok_or_else(|| Error::Invalid("tile count overflow".into()))?)
        .map_err(|_| {
            Error::Invalid("tile definitions exceed available address space or memory".into())
        })?;
    for (contig, length) in sizes {
        let length = *length;
        let mut start = 0;
        while start < length {
            let end = start.saturating_add(width).min(length);
            features.push(Feature {
                id: format!("{contig}:{start}-{end}"),
                contig: contig.clone(),
                start,
                end,
            });
            start = end;
        }
    }
    Ok(features)
}

#[derive(Debug)]
struct Entry {
    row: usize,
    start: u64,
    end: u64,
    subtree_max_end: u64,
}

fn update_max_ends(entries: &mut [Entry]) -> u64 {
    let midpoint = entries.len() / 2;
    let (left, rest) = entries.split_at_mut(midpoint);
    let Some((root, right)) = rest.split_first_mut() else {
        return 0;
    };
    root.subtree_max_end = root
        .end
        .max(update_max_ends(left))
        .max(update_max_ends(right));
    root.subtree_max_end
}

fn visit_entries<T>(
    entries: &[Entry],
    start: u64,
    end: u64,
    visitor: &mut impl FnMut(usize, u64, u64) -> ControlFlow<T>,
) -> ControlFlow<T> {
    let midpoint = entries.len() / 2;
    let (left, rest) = entries.split_at(midpoint);
    let Some((root, right)) = rest.split_first() else {
        return ControlFlow::Continue(());
    };
    if root.subtree_max_end <= start || entries[0].start >= end {
        return ControlFlow::Continue(());
    }
    visit_entries(left, start, end, visitor)?;
    if root.start < end && start < root.end {
        visitor(root.row, root.start, root.end)?;
    }
    visit_entries(right, start, end, visitor)
}

/// A borrowed contig dictionary and compact per-contig feature assignment tree.
/// Only the matrix and QC kernels use this adapter.
pub(crate) struct FeatureIndex<'a> {
    contigs: HashMap<&'a str, Vec<Entry>>,
}

impl<'a> FeatureIndex<'a> {
    pub(crate) fn new(features: &'a [Feature]) -> Result<Self> {
        let mut contigs = HashMap::<&str, Vec<Entry>>::new();
        for (row, feature) in features.iter().enumerate() {
            if feature.start >= feature.end
                || !valid_label(&feature.contig)
                || !valid_label(&feature.id)
            {
                return Err(Error::Invalid(format!(
                    "invalid feature at row {}",
                    row + 1
                )));
            }
            contigs.entry(&feature.contig).or_default().push(Entry {
                row,
                start: feature.start,
                end: feature.end,
                subtree_max_end: 0,
            });
        }
        for entries in contigs.values_mut() {
            entries.sort_unstable_by_key(|entry| (entry.start, entry.end, entry.row));
            update_max_ends(entries);
        }
        Ok(Self { contigs })
    }

    pub(crate) fn visit<T>(
        &self,
        contig: &str,
        start: u64,
        end: u64,
        mut visitor: impl FnMut(usize, u64, u64) -> ControlFlow<T>,
    ) -> ControlFlow<T> {
        match self.contigs.get(contig) {
            Some(entries) if start < end => visit_entries(entries, start, end, &mut visitor),
            _ => ControlFlow::Continue(()),
        }
    }

    pub(crate) fn overlaps(&self, contig: &str, start: u64, end: u64) -> bool {
        self.visit(contig, start, end, |_, _, _| ControlFlow::Break(()))
            .is_break()
    }
}

pub(crate) fn validate_fragment(fragment: FragmentRef<'_>) -> Result<()> {
    if fragment.start >= fragment.end
        || fragment.support == 0
        || !valid_label(fragment.contig)
        || !valid_label(fragment.barcode)
    {
        return Err(Error::Invalid(format!(
            "invalid fragment at {}:{}-{}",
            fragment.contig, fragment.start, fragment.end
        )));
    }
    Ok(())
}

pub(crate) fn checked_add(target: &mut u64, value: u64) -> Result<()> {
    *target = target
        .checked_add(value)
        .ok_or_else(|| Error::Invalid("accessibility count overflow".into()))?;
    Ok(())
}

fn validate_options(options: &MatrixOptions) -> Result<()> {
    if matches!(
        options.counting,
        CountingStrategy::Insertion | CountingStrategy::PairedInsertion
    ) && options.coordinates != CoordinateState::Tn5Adjusted
    {
        return Err(Error::Invalid(
            "insertion counting requires Tn5-adjusted fragments".into(),
        ));
    }
    if options.counting == CountingStrategy::Binary && options.weight_by_support {
        return Err(Error::Invalid(
            "binary counting cannot be weighted by read support".into(),
        ));
    }
    Ok(())
}

fn contribution(
    strategy: CountingStrategy,
    fragment: FragmentRef<'_>,
    start: u64,
    end: u64,
) -> u64 {
    match strategy {
        CountingStrategy::Fragment | CountingStrategy::Binary => 1,
        CountingStrategy::Coverage => fragment.end.min(end) - fragment.start.max(start),
        CountingStrategy::Insertion => {
            let left = start <= fragment.start && fragment.start < end;
            let right = start < fragment.end && fragment.end <= end;
            u64::from(left) + u64::from(right)
        }
        CountingStrategy::PairedInsertion => {
            u64::from(start <= fragment.start && fragment.end <= end)
        }
    }
}

struct Counts<'a> {
    cells: BTreeSet<&'a str>,
    entries: HashMap<(&'a str, usize), u64>,
    options: MatrixOptions,
}

impl<'a> Counts<'a> {
    fn new(options: MatrixOptions) -> Self {
        Self {
            cells: BTreeSet::new(),
            entries: HashMap::new(),
            options,
        }
    }

    fn hit(&mut self, fragment: FragmentRef<'a>, row: usize, start: u64, end: u64) -> Result<()> {
        let unit = contribution(self.options.counting, fragment, start, end);
        if unit == 0 {
            return Ok(());
        }
        let weight = if self.options.weight_by_support {
            fragment.support
        } else {
            1
        };
        let amount = unit
            .checked_mul(weight)
            .ok_or_else(|| Error::Invalid("weighted accessibility count overflow".into()))?;
        let count = self.entries.entry((fragment.barcode, row)).or_default();
        if self.options.counting == CountingStrategy::Binary {
            *count = 1;
        } else {
            checked_add(count, amount)?;
        }
        Ok(())
    }

    fn finish(self, features: Vec<Feature>) -> Result<AccessibilityMatrix> {
        let mut entries: Vec<_> = self.entries.into_iter().collect();
        entries.sort_unstable_by_key(|(key, _)| *key);
        let nnz = entries.len();
        let mut entries = entries.into_iter().peekable();
        let mut offsets = Vec::with_capacity(self.cells.len() + 1);
        let mut rows = Vec::with_capacity(nnz);
        let mut values = Vec::with_capacity(nnz);
        let mut barcodes = Vec::with_capacity(self.cells.len());
        offsets.push(0);
        for cell in self.cells {
            barcodes.push(cell.to_owned());
            while let Some(((_, row), value)) =
                entries.next_if(|((barcode, _), _)| *barcode == cell)
            {
                rows.push(u32::try_from(row).map_err(numeric_error)?);
                values.push(value);
            }
            offsets.push(values.len() as u64);
        }
        let mut result =
            AccessibilityMatrix::from_compact(features, barcodes, offsets, rows, values)?;
        result.provenance = Some(crate::provenance::Provenance::new(&self.options));
        Ok(result)
    }
}

/// Count fragments from one sample against overlapping or nested features.
/// Rows retain feature order and columns contain every observed barcode.
pub fn build(
    fragments: &[Fragment],
    features: &[Feature],
    options: &MatrixOptions,
) -> Result<AccessibilityMatrix> {
    build_from(fragments.iter().map(FragmentRef::from), features, options)
}

/// Count an iterator of borrowed fragments without materializing an owned input copy.
pub fn build_from<'a>(
    fragments: impl IntoIterator<Item = FragmentRef<'a>>,
    features: &[Feature],
    options: &MatrixOptions,
) -> Result<AccessibilityMatrix> {
    validate_options(options)?;
    let mut seen = BTreeSet::new();
    for feature in features {
        if !seen.insert(&feature.id) {
            return Err(Error::Invalid(format!(
                "duplicate feature ID: {}",
                feature.id
            )));
        }
    }
    let index = FeatureIndex::new(features)?;
    let mut counts = Counts::new(*options);
    for fragment in fragments {
        validate_fragment(fragment)?;
        counts.cells.insert(fragment.barcode);
        let mut visit = |row, start, end| match counts.hit(fragment, row, start, end) {
            Ok(()) => ControlFlow::Continue(()),
            Err(error) => ControlFlow::Break(error),
        };
        let first_end = fragment.start + 1;
        let right_start = fragment.end - 1;
        let outcome = match options.counting {
            CountingStrategy::Insertion => {
                // Handle both endpoint contributions in one hit when the
                // feature contains both. The second query skips those rows.
                if let ControlFlow::Break(error) =
                    index.visit(fragment.contig, fragment.start, first_end, &mut visit)
                {
                    return Err(error);
                }
                index.visit(
                    fragment.contig,
                    right_start,
                    fragment.end,
                    |row, start, end| {
                        if start <= fragment.start {
                            ControlFlow::Continue(())
                        } else {
                            visit(row, start, end)
                        }
                    },
                )
            }
            CountingStrategy::PairedInsertion => {
                index.visit(fragment.contig, fragment.start, first_end, visit)
            }
            _ => index.visit(fragment.contig, fragment.start, fragment.end, visit),
        };
        if let ControlFlow::Break(error) = outcome {
            return Err(error);
        }
    }
    counts.finish(features.to_vec())
}

/// Count fixed-width tiles using direct endpoint or fragment-span arithmetic.
pub fn build_tiles(
    fragments: &[Fragment],
    sizes: &[(String, u64)],
    width: u64,
    options: &MatrixOptions,
) -> Result<AccessibilityMatrix> {
    build_tiles_from(
        fragments.iter().map(FragmentRef::from),
        sizes,
        width,
        options,
    )
}

/// Assign borrowed fragments to fixed-width tiles without copying the input rows.
pub fn build_tiles_from<'a>(
    fragments: impl IntoIterator<Item = FragmentRef<'a>>,
    sizes: &[(String, u64)],
    width: u64,
    options: &MatrixOptions,
) -> Result<AccessibilityMatrix> {
    validate_options(options)?;
    let features = tiles(sizes, width)?;
    let mut offsets = HashMap::with_capacity(sizes.len());
    let mut next = 0;
    for (contig, length) in sizes {
        offsets.insert(contig.as_str(), (next, *length));
        // The full tile count has already been checked by tiles.
        next += length.div_ceil(width) as usize;
    }
    let mut counts = Counts::new(*options);
    for fragment in fragments {
        validate_fragment(fragment)?;
        let (offset, length) = offsets.get(fragment.contig).ok_or_else(|| {
            Error::Invalid(format!(
                "fragment contig absent from genome sizes: {}",
                fragment.contig
            ))
        })?;
        if fragment.end > *length {
            return Err(Error::Invalid(format!(
                "fragment past end of contig {}",
                fragment.contig
            )));
        }
        counts.cells.insert(fragment.barcode);
        let first = offset + (fragment.start / width) as usize;
        let last = offset + ((fragment.end - 1) / width) as usize;
        let mut hit =
            |row: usize| counts.hit(fragment, row, features[row].start, features[row].end);
        match options.counting {
            CountingStrategy::Insertion if first != last => {
                hit(first)?;
                hit(last)?;
            }
            CountingStrategy::Insertion | CountingStrategy::PairedInsertion if first == last => {
                hit(first)?
            }
            CountingStrategy::PairedInsertion => continue,
            _ => {
                for row in first..=last {
                    hit(row)?;
                }
            }
        }
    }
    counts.finish(features)
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::GzDecoder;
    use std::io::Read;

    pub(crate) fn fragment(
        contig: &str,
        barcode: &str,
        start: u64,
        end: u64,
        support: u64,
    ) -> Fragment {
        Fragment {
            contig: contig.to_owned(),
            barcode: barcode.to_owned(),
            start,
            end,
            support,
            strand: None,
        }
    }

    fn options(counting: CountingStrategy) -> MatrixOptions {
        MatrixOptions {
            counting,
            weight_by_support: false,
            coordinates: CoordinateState::Tn5Adjusted,
        }
    }

    const STRATEGIES: [CountingStrategy; 5] = [
        CountingStrategy::Fragment,
        CountingStrategy::Insertion,
        CountingStrategy::PairedInsertion,
        CountingStrategy::Coverage,
        CountingStrategy::Binary,
    ];

    #[test]
    fn matrix_matches_basewise_oracle_for_overlaps_and_ties() -> Result<()> {
        let definitions = "chr1\t2\t4\tinner\nchr1\t0\t9\touter\nchr1\t7\t9\tright\nchr2\t0\t1\tonly\nchr3\t0\t1\tempty\n";
        let features = read_bed(definitions.as_bytes())?;
        let fragments = [
            fragment("chr2", "A", 0, 1, 7),
            fragment("chr1", "B", 0, 1, 2),
            fragment("chr1", "A", 2, 9, 3),
            fragment("chr1", "A", 3, 4, 5),
            fragment("chr4", "C", 0, 1, 1),
        ];
        for counting in STRATEGIES {
            for weight_by_support in [false, true] {
                if counting == CountingStrategy::Binary && weight_by_support {
                    continue;
                }
                let matrix = build(
                    &fragments,
                    &features,
                    &MatrixOptions {
                        weight_by_support,
                        ..options(counting)
                    },
                )?;
                assert_eq!(matrix.features(), features);
                assert_eq!(matrix.barcodes(), ["A", "B", "C"]);
                assert_eq!(
                    *matrix.column_offsets().last().unwrap(),
                    matrix.values().len()
                );
                for (col, barcode) in matrix.barcodes().iter().enumerate() {
                    let range = matrix.column_offsets()[col]..matrix.column_offsets()[col + 1];
                    let actual: HashMap<_, _> = matrix.row_indices()[range.clone()]
                        .iter()
                        .copied()
                        .zip(matrix.values()[range].iter().copied())
                        .collect();
                    for (row, feature) in features.iter().enumerate() {
                        let mut expected = 0;
                        for f in fragments
                            .iter()
                            .filter(|f| &f.barcode == barcode && f.contig == feature.contig)
                        {
                            let bases = (f.start..f.end)
                                .filter(|base| (feature.start..feature.end).contains(base))
                                .count() as u64;
                            let cut_hits = [f.start, f.end - 1]
                                .into_iter()
                                .filter(|base| (feature.start..feature.end).contains(base))
                                .count();
                            let unit = match counting {
                                CountingStrategy::Fragment | CountingStrategy::Binary => {
                                    u64::from(bases > 0)
                                }
                                CountingStrategy::Coverage => bases,
                                CountingStrategy::Insertion => cut_hits as u64,
                                CountingStrategy::PairedInsertion => u64::from(cut_hits == 2),
                            };
                            expected += unit * if weight_by_support { f.support } else { 1 };
                        }
                        if counting == CountingStrategy::Binary {
                            expected = expected.min(1);
                        }
                        assert_eq!(
                            actual.get(&row).copied().unwrap_or(0),
                            expected,
                            "{counting:?} {barcode} row {row}"
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn arithmetic_tiles_match_interval_assignment_including_terminal_bases() -> Result<()> {
        let sizes = [("chr2".to_owned(), 5), ("chr1".to_owned(), 9)];
        let features = tiles(&sizes, 4)?;
        assert_eq!(
            features.iter().map(|f| f.id.as_str()).collect::<Vec<_>>(),
            ["chr2:0-4", "chr2:4-5", "chr1:0-4", "chr1:4-8", "chr1:8-9",]
        );
        let fragments = [
            fragment("chr1", "B", 0, 9, 7),
            fragment("chr2", "A", 3, 5, 2),
            fragment("chr1", "A", 8, 9, 2),
            fragment("chr1", "A", 3, 4, 1),
        ];
        for strategy in STRATEGIES {
            assert_eq!(
                build(&fragments, &features, &options(strategy))?,
                build_tiles(&fragments, &sizes, 4, &options(strategy))?
            );
        }
        assert!(
            build_tiles(
                &[fragment("chr1", "B", 0, 10, 1)],
                &sizes,
                4,
                &options(CountingStrategy::Fragment)
            )
            .is_err()
        );
        Ok(())
    }

    #[test]
    fn invalid_profiles_and_arithmetic_fail_explicitly() -> Result<()> {
        let features = read_bed("chr1\t1\t4\tpeak\n".as_bytes())?;
        let fragments = [fragment("chr1", "A", 1, 4, u64::MAX)];
        assert!(
            build(
                &fragments,
                &features,
                &MatrixOptions {
                    weight_by_support: true,
                    ..options(CountingStrategy::Insertion)
                }
            )
            .is_err()
        );
        assert!(
            build(
                &fragments,
                &features,
                &MatrixOptions {
                    coordinates: CoordinateState::Unknown,
                    ..options(CountingStrategy::PairedInsertion)
                }
            )
            .is_err()
        );
        assert!(
            build(
                &fragments,
                &features,
                &MatrixOptions {
                    weight_by_support: true,
                    ..options(CountingStrategy::Binary)
                }
            )
            .is_err()
        );
        Ok(())
    }

    #[test]
    fn mex_preserves_exact_counts_row_order_and_modality() -> Result<()> {
        let features = read_bed("chr2\t0\t2\tfirst\nchr1\t2\t4\tsecond\n".as_bytes())?;
        let fragments = [
            fragment("chr2", "B", 0, 1, 16_777_217),
            fragment("chr9", "A", 0, 1, 1),
        ];
        let matrix = build(
            &fragments,
            &features,
            &MatrixOptions {
                weight_by_support: true,
                ..options(CountingStrategy::Fragment)
            },
        )?;
        let temp = tempfile::tempdir()?;
        let path = temp.path().join("mex");
        matrix.write_mex(&path)?;
        let gunzip = |name: &str| -> Result<String> {
            let mut text = String::new();
            GzDecoder::new(File::open(path.join(name))?).read_to_string(&mut text)?;
            Ok(text)
        };
        assert_eq!(
            gunzip("matrix.mtx.gz")?,
            "%%MatrixMarket matrix coordinate integer general\n2 2 1\n1 2 16777217\n"
        );
        assert_eq!(gunzip("barcodes.tsv.gz")?, "A\nB\n");
        assert_eq!(
            gunzip("features.tsv.gz")?,
            "first\tfirst\tPeaks\nsecond\tsecond\tPeaks\n"
        );
        assert_eq!(
            fs::read_to_string(path.join("peaks.bed"))?,
            "chr2\t0\t2\nchr1\t2\t4\n"
        );
        assert!(matrix.write_mex(&path).is_err());
        Ok(())
    }
}

#[test]
fn compact_counts_retain_exact_values_and_lazy_compatibility() -> Result<()> {
    let matrix = AccessibilityMatrix::from_compact(
        read_bed(&b"chr1\t0\t1"[..])?,
        vec!["a".into(), "b".into()],
        vec![0, 0, 1],
        vec![0],
        vec![u64::MAX],
    )?;
    assert_eq!(
        matrix.view().segment(1),
        Some((&[0u32][..], &[u64::MAX][..]))
    );
    assert!(matrix.counts.rows.get().is_none());
    assert_eq!(matrix.row_indices(), [0]);
    assert_eq!(matrix.column_offsets(), [0, 0, 1]);
    Ok(())
}
