mod limits;
mod publication;
use clap::{Args, Parser, Subcommand, ValueEnum};
use flate2::{Compression, write::GzEncoder};
use kira_atac::{
    Error, Hardware, Result,
    alignment::{self, AlignmentOptions},
    annotation,
    barcode::{BarcodeWhitelist, Correction},
    cache::{Cache, CacheMetadata, FragmentRef},
    coverage::{self, CoverageMode, CoverageOptions},
    differential::{self, DifferentialOptions},
    external_sort,
    fragment::{CoordinateState, Fragment, FragmentReader, buffered_input},
    gene_activity::{self, ActivityRegion},
    matrix::{self, CountingStrategy, MatrixOptions},
    motifs::{self, MotifOccurrence},
    multi_sample,
    normalization::{self, LsiOptions, TfidfMethod, TfidfOptions, TfidfParameters},
    peaks::{self, PeakOptions},
    provenance::Deduplication,
    pseudobulk::{self, Metadata},
    qc::{self, QcOptions, TssIndex, TssOptions},
    reference::{self, Identity},
};
use publication::{Batch, output, write_directory};
use std::{
    fs::{self, File},
    io::{self, BufRead, BufWriter, Write},
    path::{Path, PathBuf},
    process::ExitCode,
};

#[derive(Parser)]
#[command(
    version,
    about = "Process ATAC-seq fragments and chromatin accessibility data"
)]
struct Cli {
    #[command(flatten)]
    limits: limits::ResourceLimits,
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Import, quality-control, filter and analyze a single fragment library.
    Run(Box<RunFiles>),
    /// Validate a fragment TSV or an explicitly selected KATAC cache.
    Validate {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        cache: bool,
    },
    /// Import a single sample and library into an indexed KATAC cache.
    ImportFragments {
        #[arg(long, value_enum, default_value = "unknown")]
        deduplication: Deduplication,
        #[command(flatten)]
        stream: StreamOptions,
        #[command(flatten)]
        files: Files,
        #[arg(long)]
        sample: String,
        #[arg(long)]
        library: String,
        /// Assembly identity label for this library.
        #[arg(long)]
        reference: String,
        #[arg(long, requires = "sizes")]
        reference_fasta: Option<PathBuf>,
        /// Optional contig bounds from a genome-sizes file.
        #[arg(long)]
        sizes: Option<PathBuf>,
        #[arg(long, default_value = "unknown")]
        coordinates: CoordinateState,
    },
    /// Export KATAC fragments as TSV.
    ExportFragments {
        #[command(flatten)]
        files: Files,
        /// Write BGZF and a BED-coordinate index using HTSlib.
        #[arg(long, value_enum)]
        index: Option<kira_atac::indexed::Index>,
    },
    /// Validate and index sorted plain, gzip or BGZF fragment TSV.
    IndexFragments {
        #[command(flatten)]
        files: Files,
        #[arg(long, value_enum, default_value = "tbi")]
        index: kira_atac::indexed::Index,
    },
    /// Report cache metadata and the row count.
    Inspect {
        #[arg(long)]
        input: PathBuf,
    },
    /// Query a cache by half-open interval or barcode.
    Query {
        #[command(flatten)]
        files: Files,
        #[arg(long,group="selector",required_unless_present_any=["barcode","regions","barcodes"])]
        contig: Option<String>,
        #[arg(long, requires = "contig", requires = "end")]
        start: Option<u64>,
        #[arg(long, requires = "contig", requires = "start")]
        end: Option<u64>,
        #[arg(long, group = "selector")]
        barcode: Option<String>,
        /// BED intervals in request order. Repeated and overlapping queries repeat their hits.
        #[arg(long, group = "selector")]
        regions: Option<PathBuf>,
        /// One exact barcode per line, in request order.
        #[arg(long, group = "selector")]
        barcodes: Option<PathBuf>,
    },
    /// Sort a fragment TSV by contig, coordinates, barcode and strand.
    SortFragments(SortFiles),
    /// Collapse identical fragment TSV rows and sum read support.
    Dedup(SortFiles),
    /// Filter fragment TSV rows by length and read support.
    FilterFragments {
        #[command(flatten)]
        files: Files,
        #[arg(long, default_value_t = 1)]
        min_length: u64,
        #[arg(long, default_value_t = u64::MAX)]
        max_length: u64,
        #[arg(long, default_value_t = 1)]
        min_support: u64,
    },
    /// Correct exact or unambiguous one-substitution fragment barcodes.
    BarcodeCorrect {
        #[command(flatten)]
        files: Files,
        #[arg(long)]
        whitelist: PathBuf,
        /// Explicitly discard rows that cannot be corrected.
        #[arg(long)]
        drop_unmatched: bool,
    },
    /// Convert paired alignments into coordinate-collapsed fragments.
    Fragments {
        #[command(flatten)]
        policy: alignment::AlignmentPolicy,
        #[command(flatten)]
        files: Files,
        #[arg(long, default_value = "CB")]
        barcode_tag: String,
        #[arg(long)]
        bulk_barcode: Option<String>,
        #[arg(long, default_value_t = 30)]
        min_mapq: u8,
        #[arg(long)]
        tn5_shift: bool,
        #[arg(long)]
        reference_fasta: Option<PathBuf>,
        #[arg(long)]
        exclude_marked_duplicates: bool,
        #[arg(long, default_value_t = 1)]
        min_length: u64,
        #[arg(long, default_value_t = u64::MAX)]
        max_length: u64,
        #[arg(long, default_value_t = 1_000_000)]
        max_pending_pairs: usize,
    },
    /// Write fragment-body or insertion coverage as bedGraph.
    Coverage {
        #[command(flatten)]
        files: Files,
        #[arg(long, value_enum, default_value = "fragment")]
        mode: CoverageKind,
        #[arg(long)]
        weight_by_support: bool,
    },
    /// Merge overlapping and adjacent peak intervals.
    UnifyPeaks {
        #[command(flatten)]
        files: Files,
        #[arg(long, default_value_t = 0)]
        max_gap: u64,
    },
    /// Call enriched insertion windows using global or local background.
    CallPeaks {
        #[command(flatten)]
        design: peaks::PeakDesign,
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        sizes: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value_t = 500)]
        bin_size: u64,
        #[arg(long, default_value_t = 0.05)]
        max_q: f64,
        #[arg(long, default_value_t = 10)]
        min_insertions: u64,
    },
    /// Retain bases supported by multiple independent peak sets.
    ConsensusPeaks {
        #[arg(long)]
        contig_aliases: Option<PathBuf>,
        /// Input identified as sample=path. Repeat for each independent sample.
        #[arg(long, required = true)]
        input: Vec<String>,
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        sizes: Option<PathBuf>,
        #[arg(long, default_value_t = 2)]
        min_samples: usize,
    },
    /// Annotate peaks with overlap and nearest-TSS relationships.
    AnnotatePeaks {
        #[arg(long)]
        contig_aliases: Option<PathBuf>,
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        genes: PathBuf,
        #[arg(long)]
        sizes: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value_t = 2000)]
        upstream: u64,
    },
    /// Count accessibility in annotated gene bodies and promoters.
    GeneActivity {
        #[command(flatten)]
        scoring: gene_activity::Scoring,
        #[arg(long)]
        contig_aliases: Option<PathBuf>,
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        genes: PathBuf,
        #[arg(long)]
        sizes: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, value_enum, default_value = "gene-body-plus-promoter")]
        region: GeneRegion,
        #[arg(long, default_value_t = 2000)]
        upstream: u64,
        #[arg(long, default_value = "fragment")]
        counting: CountingStrategy,
    },
    /// Report a fragment TSV's length distribution and supporting read pairs.
    FragmentStats(Files),
    /// Calculate per-cell fragment quality metrics from a KATAC cache.
    Qc {
        #[arg(long, value_enum, default_value = "native")]
        qc_profile: qc::Profile,
        #[arg(long)]
        contig_aliases: Option<PathBuf>,
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        peaks: Option<PathBuf>,
        #[arg(long)]
        blacklist: Option<PathBuf>,
        #[arg(long, requires = "sizes")]
        tss: Option<PathBuf>,
        #[arg(long, requires = "tss")]
        tss_cohort: Option<PathBuf>,
        #[arg(long)]
        sizes: Option<PathBuf>,
        #[arg(long, value_delimiter = ',')]
        mitochondrial_contigs: Vec<String>,
        #[arg(long)]
        tss_center_radius: Option<u64>,
        #[arg(long)]
        tss_flank_start: Option<u64>,
        #[arg(long)]
        tss_flank_end: Option<u64>,
    },
    /// Keep cells meeting a minimum fragment row count in a new cache.
    FilterCells {
        #[command(flatten)]
        files: Files,
        #[arg(long)]
        min_fragments: u64,
    },
    /// Report selected peaks by total count and number of cells with nonzero counts.
    SelectFeatures {
        #[command(flatten)]
        files: Files,
        #[arg(long, default_value_t = 1)]
        min_count: u64,
        #[arg(long, default_value_t = 1)]
        min_cells: usize,
    },
    /// Normalize sparse integer counts into a separate real-valued matrix.
    Tfidf {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value = "kira")]
        method: TfidfMethod,
        #[arg(long, default_value_t = 10000.0)]
        scale: f64,
        #[arg(long, conflicts_with_all = ["method", "scale"])]
        idf: Option<PathBuf>,
    },
    /// Import Cell Ranger counts, retaining paired RNA columns for ARC.
    ImportMatrix(Box<kira_atac::tenx::Import>),
    /// Export a KIRA peak bundle as Cell Ranger MEX.
    ExportMatrix {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, value_enum)]
        format: kira_atac::tenx::Profile,
    },
    /// Convert annotated ATAC layers and sparse exchange formats.
    Interchange(Box<kira_atac::interchange::Interchange>),
    /// Fit a portable LSI model from reference counts.
    FitLsi {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        model: PathBuf,
        #[arg(long)]
        components: usize,
        #[arg(long, default_value = "kira")]
        method: TfidfMethod,
        #[arg(long, default_value_t = 10000.0)]
        scale: f64,
        #[arg(long, default_value_t = 0)]
        seed: u64,
        #[arg(long, default_value_t = 100)]
        max_iterations: usize,
        #[arg(long, default_value_t = 8)]
        oversampling: usize,
        #[arg(long, default_value_t = 1e-8)]
        tolerance: f64,
        #[arg(long,default_value_t=1<<30)]
        memory_limit: usize,
    },
    /// Project raw query cells into a fitted ATAC reference.
    Project {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        model: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long,default_value_t=1<<30)]
        memory_limit: usize,
    },
    /// Compute LSI from normalized MEX or directly from raw counts.
    Lsi {
        #[arg(long)]
        counts: bool,
        #[arg(long, requires = "counts", default_value = "kira")]
        method: TfidfMethod,
        #[arg(long, requires = "counts", default_value_t = 10000.0)]
        scale: f64,
        #[arg(long)]
        allow_unconverged: bool,
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        components: usize,
        #[arg(long, default_value_t = 0)]
        seed: u64,
        #[arg(long, default_value_t = 100)]
        max_iterations: usize,
        #[arg(long, default_value_t = 1e-8)]
        tolerance: f64,
        #[arg(long, default_value_t = 8)]
        oversampling: usize,
        /// Numerical workspace limit in bytes, separate from the input sparse matrix.
        #[arg(long, default_value_t = 1024 * 1024 * 1024)]
        memory_limit: usize,
    },
    /// Test motif presence enrichment in selected peaks against a peak universe.
    MotifEnrichment {
        #[command(flatten)]
        matching: motifs::Matching,
        /// File with one background peak identifier per line.
        #[arg(long)]
        background: PathBuf,
        /// File with one selected peak identifier per line.
        #[arg(long)]
        selected: PathBuf,
        /// TSV with columns peak_id and motif_id.
        #[arg(long)]
        occurrences: PathBuf,
        #[arg(long)]
        out: PathBuf,
    },
    /// Concatenate same-reference matrices with sample-scoped cell identities.
    MergeMatrices {
        /// Accept unverified count units and reference for legacy bundles.
        #[arg(long)]
        allow_legacy: bool,
        /// Input identified as sample=path. Repeat for each distinct sample.
        #[arg(long, required = true)]
        input: Vec<String>,
        #[arg(long)]
        out: PathBuf,
    },
    /// Sum raw counts by independent sample and optional metadata strata.
    Pseudobulk {
        /// Accept externally verified sample assignments from a multiplexed library.
        #[arg(long)]
        multiplexed: bool,
        /// Accept unverified count units and reference for legacy bundles.
        #[arg(long)]
        allow_legacy: bool,
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        metadata: PathBuf,
        #[arg(long, value_delimiter = ',')]
        group_by: Vec<String>,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value_t = 1)]
        min_cells: usize,
    },
    /// Compare conditions in a pseudobulk stratum with a sample-level design.
    Differential {
        /// Accept unverified count units and reference for legacy bundles.
        #[arg(long)]
        allow_legacy: bool,
        #[command(flatten)]
        design: differential::DifferentialDesign,
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        metadata: PathBuf,
        /// Contrast in field,treated,control order.
        #[arg(long)]
        contrast: String,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value_t = 2)]
        min_replicates: usize,
        #[arg(long, default_value_t = 9999)]
        permutations: usize,
        #[arg(long, default_value_t = 0)]
        seed: u64,
    },
    /// Construct a sparse features-by-cells matrix from a KATAC cache.
    Matrix {
        #[command(flatten)]
        blocks: matrix::Blocks,
        /// Declare whether duplicate fragment rows were collapsed upstream.
        #[arg(long, value_enum, default_value = "unknown")]
        deduplication: Deduplication,
        #[arg(long)]
        contig_aliases: Option<PathBuf>,
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long = "type", value_enum)]
        matrix_type: MatrixType,
        #[arg(long)]
        features: Option<PathBuf>,
        #[arg(long)]
        sizes: Option<PathBuf>,
        #[arg(long, requires = "sizes")]
        bin_size: Option<u64>,
        #[arg(long, default_value = "fragment")]
        counting: CountingStrategy,
        #[arg(long)]
        weight_by_support: bool,
        #[arg(long, value_enum, default_value = "kira-mex")]
        format: MatrixFormat,
    },
}

#[derive(Args)]
struct RunFiles {
    #[arg(long, value_enum, default_value = "native")]
    qc_profile: qc::Profile,
    #[command(flatten)]
    blocks: matrix::Blocks,
    #[command(flatten)]
    stream: StreamOptions,
    #[arg(long, value_enum, default_value = "unknown")]
    deduplication: Deduplication,
    #[arg(long)]
    contig_aliases: Option<PathBuf>,
    #[command(flatten)]
    cell_filters: qc::CellFilters,
    #[arg(long)]
    fragments: PathBuf,
    #[arg(long)]
    sample: String,
    #[arg(long)]
    library: String,
    #[arg(long)]
    reference: String,
    #[arg(long)]
    reference_fasta: Option<PathBuf>,
    #[arg(long, default_value = "unknown")]
    coordinates: CoordinateState,
    #[arg(long)]
    sizes: PathBuf,
    #[arg(long)]
    peaks: PathBuf,
    #[arg(long)]
    blacklist: Option<PathBuf>,
    #[arg(long)]
    tss: Option<PathBuf>,
    #[arg(long, requires = "tss")]
    tss_cohort: Option<PathBuf>,
    #[arg(long, default_value_t = 1)]
    min_fragments: u64,
    #[arg(long, requires = "tss")]
    min_tss_enrichment: Option<f64>,
    #[arg(long, default_value = "fragment")]
    counting: CountingStrategy,
    #[arg(long)]
    tfidf: bool,
    #[arg(long)]
    lsi_components: Option<usize>,
    #[arg(long)]
    out: PathBuf,
}

#[derive(Args)]
struct SortFiles {
    #[command(flatten)]
    files: Files,
    /// Approximate fragment payload budget per sorted run in bytes.
    #[arg(long, default_value_t = 64 * 1024 * 1024)]
    run_bytes: usize,
    #[arg(long)]
    temp_dir: Option<PathBuf>,
}

#[derive(Args)]
struct Files {
    /// Input file. Use '-' for supported stdin-consuming operations.
    #[arg(long)]
    input: PathBuf,
    /// Output file. Use '-' for stdout or a .gz suffix for gzip.
    #[arg(long, alias = "out")]
    output: PathBuf,
}

#[derive(Clone, ValueEnum)]
enum CoverageKind {
    Fragment,
    Insertion,
}

#[derive(Clone, ValueEnum)]
enum GeneRegion {
    GeneBody,
    Promoter,
    GeneBodyPlusPromoter,
}

#[derive(Clone, ValueEnum)]
enum MatrixType {
    Peaks,
    Custom,
    Tiles,
}

#[derive(Clone, ValueEnum)]
enum MatrixFormat {
    #[value(name = "kira-mex", alias = "10x")]
    Mex,
    #[value(name = "10x-atac")]
    Atac,
    #[value(name = "10x-arc")]
    Arc,
    MatrixMarket,
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn input(path: &Path) -> Result<Box<dyn BufRead>> {
    if path == Path::new("-") {
        buffered_input(io::stdin())
    } else {
        buffered_input(File::open(path)?)
    }
}

fn records(path: &Path) -> Result<impl Iterator<Item = Result<Fragment>>> {
    FragmentReader::new(input(path)?)
}

#[derive(Args)]
struct StreamOptions {
    /// Budget in bytes for each external sort run.
    #[arg(long,default_value_t=64*1024*1024)]
    sort_memory: usize,
    /// Require full cache order including strand and support tie breaks.
    #[arg(long)]
    sorted: bool,
}
impl StreamOptions {
    fn import(
        &self,
        path: &Path,
        source: &Path,
        meta: &CacheMetadata,
        sizes: Option<&[(String, u64)]>,
        identity: Option<&Identity>,
        deduplication: Deduplication,
    ) -> Result<()> {
        let lengths = sizes.map(|s| {
            s.iter()
                .map(|(c, n)| (c.as_str(), *n))
                .collect::<std::collections::HashMap<_, _>>()
        });
        let stream = records(source)?.map(|item| {
            let f = item?;
            if let Some(lengths) = &lengths
                && lengths.get(f.contig.as_str()).is_none_or(|&n| f.end > n)
            {
                return Err(invalid(format!(
                    "fragment {}:{}-{} outside genome sizes",
                    f.contig, f.start, f.end
                )));
            }
            Ok(f)
        });
        Cache::write_declared(
            path,
            meta,
            stream,
            identity,
            self.sort_memory,
            self.sorted,
            deduplication,
        )
    }
}

fn write_fragments(path: &Path, fragments: impl IntoIterator<Item = Fragment>) -> Result<()> {
    output(path, |writer| {
        for fragment in fragments {
            fragment.write_tsv(&mut *writer)?;
        }
        Ok(())
    })
}

fn validate_bounds<'a>(
    fragments: impl IntoIterator<Item = FragmentRef<'a>>,
    sizes: &[(String, u64)],
) -> Result<()> {
    let lengths = sizes
        .iter()
        .map(|(name, length)| (name.as_str(), *length))
        .collect::<std::collections::HashMap<_, _>>();
    for fragment in fragments {
        let length = lengths.get(fragment.contig).ok_or_else(|| {
            invalid(format!(
                "contig {} is missing from genome sizes",
                fragment.contig
            ))
        })?;
        if fragment.end > *length {
            return Err(invalid(format!(
                "fragment {}:{}-{} exceeds contig length {length}",
                fragment.contig, fragment.start, fragment.end
            )));
        }
    }
    Ok(())
}

#[derive(Default)]
struct ReferenceContext(std::collections::HashMap<String, String>);

impl ReferenceContext {
    fn read(path: Option<&Path>) -> Result<Self> {
        let mut aliases = Self::default();
        let Some(path) = path else { return Ok(aliases) };
        let mut targets = std::collections::HashSet::new();
        for line in input(path)?.lines() {
            let line = line?;
            let (from, to) = line
                .split_once('\t')
                .ok_or_else(|| invalid("expected two tab-separated contig names"))?;
            if from.is_empty()
                || to.is_empty()
                || from == to
                || line.chars().any(|v| v.is_control() && v != '\t')
                || to.contains('\t')
                || aliases.0.insert(from.to_owned(), to.to_owned()).is_some()
                || !targets.insert(to.to_owned())
            {
                return Err(invalid("invalid or non-bijective contig aliases"));
            }
        }
        if aliases.0.keys().any(|x| targets.contains(x)) {
            return Err(invalid("chained contig aliases are ambiguous"));
        }
        Ok(aliases)
    }

    fn apply<'a>(&self, names: impl Iterator<Item = &'a mut String>) -> Result<()> {
        if self.0.is_empty() {
            return Ok(());
        }
        let mut seen = std::collections::HashMap::new();
        for name in names {
            let replacement = self.0.get(name).unwrap_or(name);
            if seen
                .get(replacement)
                .is_some_and(|previous| previous != name)
            {
                return Err(invalid(
                    "multiple input contigs map to the same reference contig",
                ));
            }
            seen.entry(replacement.clone())
                .or_insert_with(|| name.clone());
            if let Some(new) = self.0.get(name) {
                name.clone_from(new);
            }
        }
        Ok(())
    }

    fn features(&self, path: &Path) -> Result<Vec<matrix::Feature>> {
        let mut features = matrix::read_bed(input(path)?)?;
        self.apply(features.iter_mut().map(|f| &mut f.contig))?;
        Ok(features)
    }
    fn bed6(&self, path: &Path) -> Result<Box<dyn BufRead>> {
        if self.0.is_empty() {
            return input(path);
        }
        let mut text = Vec::new();
        let mut seen = std::collections::HashMap::new();
        for line in input(path)?.lines() {
            let line = line?;
            if !line.starts_with('#')
                && let Some((name, rest)) = line.split_once('\t')
            {
                let target = self.0.get(name).map_or(name, String::as_str);
                if seen
                    .insert(target.to_string(), name.to_string())
                    .is_some_and(|old| old != name)
                {
                    return Err(invalid("ambiguous gene contig aliases"));
                }
                writeln!(text, "{target}\t{rest}")?;
            } else {
                writeln!(text, "{line}")?;
            }
        }
        Ok(Box::new(io::Cursor::new(text)))
    }
    fn tss(&self, path: &Path) -> Result<Vec<qc::TssSite>> {
        let mut sites = qc::read_tss_bed(input(path)?)?;
        self.apply(sites.iter_mut().map(|f| &mut f.contig))?;
        Ok(sites)
    }
}

fn identify(sizes: &[(String, u64)], fasta: Option<&Path>) -> Result<Identity> {
    match fasta {
        Some(path) => Identity::new(sizes, Some(&mut input(path)?)),
        None => Identity::new(sizes, None),
    }
}

fn mitochondrial(cache: &Cache, sizes: Option<&[(String, u64)]>, names: &[String]) -> Result<()> {
    for name in names {
        if let Some(sizes) = sizes {
            if !sizes.iter().any(|(c, _)| c == name) {
                return Err(invalid(format!("unknown mitochondrial contig {name}")));
            }
        } else if !cache.contig_counts().any(|(c, _)| c == name) {
            return Err(invalid(format!(
                "unobserved mitochondrial contig {name}. Supply --sizes to verify an empty contig"
            )));
        }
    }
    Ok(())
}

fn checked_sizes(cache: &Cache, sizes: &[(String, u64)]) -> Result<()> {
    reference::check_sizes(cache, sizes)?;
    validate_bounds(cache.fragments(), sizes)
}

fn check_regions(cache: &Cache, features: &[matrix::Feature], source: &str) -> Result<()> {
    reference::check_overlap(cache, features.iter().map(|f| f.contig.as_str()), source)
}

fn validate_feature_bounds(features: &[matrix::Feature], sizes: &[(String, u64)]) -> Result<()> {
    let bounds = sizes
        .iter()
        .map(|(contig, len)| (contig.as_str(), *len))
        .collect::<std::collections::HashMap<_, _>>();
    for feature in features {
        if bounds
            .get(feature.contig.as_str())
            .is_none_or(|length| feature.end > *length)
        {
            return Err(invalid(format!(
                "feature {} is outside supplied genome sizes",
                feature.id
            )));
        }
    }
    Ok(())
}

fn sort_fragments(options: SortFiles, collapse: bool) -> Result<()> {
    let fragments = records(&options.files.input)?;
    output(&options.files.output, |writer| {
        external_sort::write_sorted(
            fragments,
            writer,
            options.run_bytes,
            options.temp_dir.as_deref(),
            collapse,
        )
    })
}

fn write_features(path: &Path, features: &[matrix::Feature]) -> Result<()> {
    output(path, |writer| {
        for feature in features {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}",
                feature.contig, feature.start, feature.end, feature.id
            )?;
        }
        Ok(())
    })
}

fn write_qc(directory: &Path, report: &qc::QcReport, metadata: &CacheMetadata) -> Result<()> {
    output(&directory.join("cells.tsv"), |writer| {
        report.write_cells(writer)
    })?;
    output(&directory.join("fragment_lengths.tsv"), |writer| {
        report.write_lengths(writer)
    })?;
    if report.tss_profile.is_some() {
        output(&directory.join("tss_profile.tsv"), |writer| {
            report.write_tss_profile(writer)
        })?;
    }
    let cells = report.cells.len();
    let fragments = report
        .cells
        .iter()
        .map(|cell| u128::from(cell.fragments))
        .sum::<u128>();
    let support = report
        .cells
        .iter()
        .map(|cell| u128::from(cell.supporting_pairs))
        .sum::<u128>();
    output(&directory.join("libraries.tsv"), |writer| {
        writeln!(
            writer,
            "sample_id\tlibrary_id\tobserved_barcodes\tfragment_rows\tsupporting_pairs"
        )?;
        writeln!(
            writer,
            "{}\t{}\t{cells}\t{fragments}\t{support}",
            metadata.sample, metadata.library
        )?;
        Ok(())
    })?;
    output(&directory.join("summary.json"), |writer| {
        writeln!(
            writer,
            "{{\"observed_barcodes\":{cells},\"fragment_rows\":{fragments},\"supporting_pairs\":{support},\"coordinate_state\":\"{}\",\"qc_profile\":{},\"tss_cohort_size\":{},\"tss_windows\":{}}}",
            metadata.coordinate_state,
            serde_json::json!(report.profile),
            report.tss_cohort_size,
            serde_json::json!(report.tss_windows)
        )?;
        Ok(())
    })?;
    output(&directory.join("report.html"), |writer| {
        writeln!(
            writer,
            "<!doctype html><html lang=\"en\"><meta charset=\"utf-8\"><title>ATAC quality control</title><h1>ATAC quality control</h1><dl><dt>Observed barcodes</dt><dd>{cells}</dd><dt>Fragment rows</dt><dd>{fragments}</dd><dt>Supporting pairs</dt><dd>{support}</dd></dl><a href=\"cells.tsv\">Per-cell metrics</a></html>"
        )?;
        Ok(())
    })
}

fn write_lsi(directory: &Path, result: &normalization::LsiResult) -> Result<()> {
    output(&directory.join("embeddings.tsv"), |writer| {
        result.write_embeddings(writer)
    })?;
    output(&directory.join("loadings.tsv"), |writer| {
        result.write_loadings(writer)
    })?;
    output(&directory.join("singular_values.tsv"), |writer| {
        result.write_singular_values(writer)
    })?;
    if !result.converged {
        eprintln!("warning: LSI tolerance not met, publishing approximate factors by request");
    }
    if !result.depth_correlations.is_empty() {
        output(&directory.join("depth_correlations.tsv"), |writer| {
            writeln!(writer, "component\tpearson_count_depth")?;
            for (i, r) in result.depth_correlations.iter().enumerate() {
                writeln!(
                    writer,
                    "{}\t{}",
                    i + 1,
                    r.map_or_else(|| "NA".into(), |v| v.to_string())
                )?;
            }
            Ok(())
        })?;
    }
    output(&directory.join("diagnostics.tsv"), |writer| {
        result.write_diagnostics(writer)
    })?;
    result.write_manifest(directory)
}

fn run_workflow(options: RunFiles) -> Result<()> {
    if options
        .min_tss_enrichment
        .is_some_and(|value| !value.is_finite() || value < 0.0)
    {
        return Err(invalid(
            "minimum TSS enrichment must be finite and nonnegative",
        ));
    }
    let metadata = CacheMetadata {
        sample: options.sample,
        library: options.library,
        reference: options.reference,
        coordinate_state: options.coordinates,
    };
    let sizes = matrix::read_genome_sizes(input(&options.sizes)?)?;
    let identity = identify(&sizes, options.reference_fasta.as_deref())?;
    let aliases = ReferenceContext::read(options.contig_aliases.as_deref())?;
    let peaks = aliases.features(&options.peaks)?;
    let blacklist = options
        .blacklist
        .map(|path| aliases.features(&path))
        .transpose()?;
    validate_feature_bounds(&peaks, &sizes)?;
    if let Some(features) = &blacklist {
        validate_feature_bounds(features, &sizes)?;
    }
    let sites = options.tss.map(|path| aliases.tss(&path)).transpose()?;

    write_directory(&options.out, |root| {
        let cache_path = root.join("fragments.katac");
        {
            options.stream.import(
                &cache_path,
                &options.fragments,
                &metadata,
                Some(&sizes),
                Some(&identity),
                options.deduplication,
            )?;
        }
        let cache = Cache::open(&cache_path)?;
        check_regions(&cache, &peaks, "peaks")?;
        if let Some(features) = &blacklist {
            check_regions(&cache, features, "blacklist")?;
        }
        let tss = sites
            .as_ref()
            .map(|sites| {
                reference::check_overlap(&cache, sites.iter().map(|f| f.contig.as_str()), "TSS")?;
                TssIndex::new(sites, &sizes, options.qc_profile.windows())
            })
            .transpose()?;
        let mut qc_options = QcOptions::new(options.coordinates);
        qc_options.deduplication = cache.deduplication();
        qc_options.profile = options.qc_profile;
        qc_options.tss_cohort = options
            .tss_cohort
            .as_deref()
            .map(qc::read_barcode_list)
            .transpose()?;
        if !options.cell_filters.mitochondrial_contigs.is_empty() {
            mitochondrial(
                &cache,
                Some(&sizes),
                &options.cell_filters.mitochondrial_contigs,
            )?;
            qc_options.mitochondrial_contigs = options.cell_filters.mitochondrial_contigs.clone();
        }
        let report = qc::compute_cache(
            &cache,
            Some(&peaks),
            blacklist.as_deref(),
            &qc_options,
            tss.as_ref(),
        )?;
        let qc_dir = root.join("qc");
        fs::create_dir(&qc_dir)?;
        write_qc(&qc_dir, &report, &metadata)?;

        let retained = qc::select(
            &report,
            &options.cell_filters,
            options.min_fragments,
            options.min_tss_enrichment,
            &qc_dir,
        )?;
        if !options.tfidf && options.lsi_components.is_none() {
            return matrix::spool_features(
                &cache,
                &peaks,
                &MatrixOptions {
                    counting: options.counting,
                    coordinates: options.coordinates,
                    weight_by_support: false,
                },
                Some(&retained),
                options.blocks,
                Some(&sizes),
                options.deduplication,
            )?
            .write_mex(&root.join("matrix"));
        }
        let counts = matrix::from_cache(
            &cache,
            &peaks,
            &MatrixOptions {
                counting: options.counting,
                coordinates: options.coordinates,
                weight_by_support: false,
            },
            Some(&retained),
            options.blocks,
        )?;
        let counts = counts.with_source(&cache, Some(&sizes), options.deduplication)?;
        counts.write_mex(&root.join("matrix"))?;
        if options.tfidf {
            let normalized = normalization::tfidf(&counts, &TfidfOptions::default())?;
            normalized.write_mex(&root.join("normalized"))?;
        }
        if let Some(components) = options.lsi_components {
            let result = normalization::lsi_counts(
                &counts,
                &TfidfOptions::default(),
                &LsiOptions {
                    components,
                    ..Default::default()
                },
            )?;
            let lsi_dir = root.join("lsi");
            fs::create_dir(&lsi_dir)?;
            write_lsi(&lsi_dir, &result)?;
        }
        Ok(())
    })
}

fn require_counts(
    matrix: &matrix::AccessibilityMatrix,
    grouped: bool,
    allow_legacy: bool,
) -> Result<()> {
    match matrix.provenance() {
        Some(p) if p.pseudobulk != grouped => Err(invalid(
            "matrix column type is incompatible with this analysis",
        )),
        Some(p) if p.reference.is_some() => Ok(()),
        _ if allow_legacy => {
            eprintln!("warning: unverified legacy count provenance");
            Ok(())
        }
        _ => Err(invalid(
            "missing ATAC count provenance. Use --allow-legacy only after checking source units and assembly",
        )),
    }
}

fn run(command: Command, limits: kira_scio::ReadLimits) -> Result<()> {
    match command {
        Command::Run(options) => run_workflow(*options)?,
        Command::Validate { input, cache } => {
            let mut count = 0u64;
            if cache {
                count = Cache::open(input)?.len() as u64;
            } else {
                for fragment in records(&input)? {
                    fragment?;
                    count += 1;
                }
            }
            println!("valid fragment rows\t{count}");
        }
        Command::ImportFragments {
            deduplication,
            stream,
            files,
            sample,
            library,
            reference,
            reference_fasta,
            sizes,
            coordinates,
        } => {
            let sizes = sizes
                .map(|p| matrix::read_genome_sizes(input(&p)?))
                .transpose()?;
            let identity = sizes
                .as_ref()
                .map(|s| identify(s, reference_fasta.as_deref()))
                .transpose()?;
            stream.import(
                &files.output,
                &files.input,
                &CacheMetadata {
                    sample,
                    library,
                    reference,
                    coordinate_state: coordinates,
                },
                sizes.as_deref(),
                identity.as_ref(),
                deduplication,
            )?;
        }
        Command::IndexFragments { files, index } => {
            kira_atac::indexed::from_tsv(input(&files.input)?, &files.output, index)?
        }
        Command::ExportFragments { files, index } => {
            let cache = Cache::open(files.input)?;
            if let Some(index) = index {
                return kira_atac::indexed::from_cache(&cache, &files.output, index);
            }
            write_fragments(
                &files.output,
                cache.fragments().map(|record| record.to_owned()),
            )?;
        }
        Command::Inspect { input } => {
            let cache = Cache::open(input)?;
            let metadata = cache.metadata();
            println!(
                "sample\t{}\nlibrary\t{}\nreference\t{}\ncoordinates\t{}\nfragment_rows\t{}",
                metadata.sample,
                metadata.library,
                metadata.reference,
                metadata.coordinate_state,
                cache.len()
            );
            println!("deduplication\t{:?}", cache.deduplication());
            if let Some(id) = cache.identity() {
                println!("sizes_sha256\t{}", id.sizes());
                if let Some(hash) = id.sequence() {
                    println!("sequence_sha256\t{hash}");
                }
            }
        }
        Command::Query {
            files,
            contig,
            start,
            end,
            barcode,
            regions,
            barcodes,
        } => {
            let cache = Cache::open(files.input)?;
            if let Some(path) = regions.or(barcodes.clone()) {
                return output(&files.output, |writer| {
                    for line in input(&path)?.lines() {
                        let line = line?;
                        if line.is_empty() || line.starts_with('#') && barcodes.is_none() {
                            continue;
                        }
                        if barcodes.is_some() {
                            if line.contains('\t') {
                                return Err(invalid("expected one barcode per line"));
                            }
                            for f in cache.for_barcode(&line) {
                                f.to_owned().write_tsv(&mut *writer)?;
                            }
                        } else {
                            let feature = matrix::read_bed(line.as_bytes())?
                                .pop()
                                .ok_or_else(|| invalid("empty BED query"))?;
                            for f in cache.query(&feature.contig, feature.start, feature.end)? {
                                f.to_owned().write_tsv(&mut *writer)?;
                            }
                        }
                    }
                    Ok(())
                });
            }
            if let Some(barcode) = barcode {
                write_fragments(
                    &files.output,
                    cache.for_barcode(&barcode).map(|record| record.to_owned()),
                )?;
            } else if let (Some(contig), Some(start), Some(end)) = (contig, start, end) {
                write_fragments(
                    &files.output,
                    cache
                        .query(&contig, start, end)?
                        .map(|record| record.to_owned()),
                )?;
            } else {
                return Err(invalid("region query requires --contig, --start and --end"));
            }
        }
        Command::SortFragments(options) => sort_fragments(options, false)?,
        Command::Dedup(options) => sort_fragments(options, true)?,
        Command::FilterFragments {
            files,
            min_length,
            max_length,
            min_support,
        } => {
            if min_length > max_length || min_support == 0 {
                return Err(invalid("invalid fragment length or support bounds"));
            }
            let fragments = records(&files.input)?;
            output(&files.output, |writer| {
                for fragment in fragments {
                    let fragment = fragment?;
                    if (min_length..=max_length).contains(&(fragment.end - fragment.start))
                        && fragment.support >= min_support
                    {
                        fragment.write_tsv(&mut *writer)?;
                    }
                }
                Ok(())
            })?;
        }
        Command::BarcodeCorrect {
            files,
            whitelist,
            drop_unmatched,
        } => {
            let whitelist =
                BarcodeWhitelist::new(input(&whitelist)?.lines().collect::<io::Result<Vec<_>>>()?)?;
            let fragments = records(&files.input)?;
            output(&files.output, |writer| {
                for fragment in fragments {
                    let mut fragment = fragment?;
                    let (sequence, suffix) = fragment
                        .barcode
                        .find('-')
                        .map_or((fragment.barcode.as_str(), ""), |boundary| {
                            fragment.barcode.split_at(boundary)
                        });
                    match whitelist.correct(sequence) {
                        Correction::Exact(_) => {}
                        Correction::Corrected(corrected) => {
                            fragment.barcode = format!("{corrected}{suffix}");
                        }
                        _ if drop_unmatched => continue,
                        status => {
                            return Err(invalid(format!(
                                "barcode {}: {status:?}",
                                fragment.barcode
                            )));
                        }
                    }
                    fragment.write_tsv(&mut *writer)?;
                }
                Ok(())
            })?;
        }
        Command::Fragments {
            policy,
            files,
            barcode_tag,
            bulk_barcode,
            min_mapq,
            tn5_shift,
            reference_fasta,
            exclude_marked_duplicates,
            min_length,
            max_length,
            max_pending_pairs,
        } => {
            let options = AlignmentOptions {
                barcode_tag,
                bulk_barcode,
                min_mapq,
                tn5_shift,
                reference_fasta,
                exclude_marked_duplicates,
                min_length,
                max_length,
                max_pending_pairs,
            };
            if let Some(path) = &policy.report
                && (path == &files.output || path.exists())
            {
                return Err(invalid(
                    "alignment report must use a separate new output path",
                ));
            }
            let mut batch = Batch::default();
            let side = policy
                .report
                .as_deref()
                .map(|p| batch.stage(p))
                .transpose()?;
            let mut report = alignment::AlignmentReport::default();
            output(&batch.primary(&files.output)?, |writer| {
                report = alignment::write_alignments(&files.input, &options, &policy, writer)?;
                Ok(())
            })?;
            if let Some(path) = side {
                output(&path, |w| report.write_tsv(w))?;
            }
            batch.publish()?;
            eprintln!(
                "coordinate state: {}. Accepted pairs: {}. Unique fragments: {}. Unmatched records: {}.",
                options.coordinate_state(),
                report.accepted_pairs,
                report.unique_fragments,
                report.unmatched_records
            );
        }
        Command::Coverage {
            files,
            mode,
            weight_by_support,
        } => {
            let cache = Cache::open(files.input)?;
            let mode = match mode {
                CoverageKind::Fragment => CoverageMode::Fragment,
                CoverageKind::Insertion => CoverageMode::Insertion,
            };
            output(&files.output, |writer| {
                coverage::write_cache(
                    &cache,
                    CoverageOptions {
                        mode,
                        coordinates: cache.metadata().coordinate_state,
                        weight_by_support,
                    },
                    writer,
                )
            })?;
        }
        Command::UnifyPeaks { files, max_gap } => {
            let features = matrix::read_bed(input(&files.input)?)?;
            write_features(&files.output, &coverage::unify_peaks(&features, max_gap)?)?;
        }
        Command::CallPeaks {
            design,
            input: path,
            sizes,
            out,
            bin_size,
            max_q,
            min_insertions,
        } => {
            let cache = Cache::open(path)?;
            let sizes = matrix::read_genome_sizes(input(&sizes)?)?;
            checked_sizes(&cache, &sizes)?;
            match cache.deduplication() {
                Deduplication::Uncollapsed => {
                    return Err(invalid(
                        "collapse coordinate duplicates before peak calling",
                    ));
                }
                Deduplication::Unknown => eprintln!(
                    "warning: peak tests assume independent fragment rows, deduplication unknown"
                ),
                _ => {}
            }
            output(&out, |writer| {
                peaks::analyze(
                    &cache,
                    &sizes,
                    &PeakOptions {
                        bin_size,
                        max_q_value: max_q,
                        min_insertions,
                        coordinates: cache.metadata().coordinate_state,
                    },
                    &design,
                    writer,
                )
            })?;
        }
        Command::ConsensusPeaks {
            contig_aliases,
            input: sets,
            sizes,
            out,
            min_samples,
        } => {
            let aliases = ReferenceContext::read(contig_aliases.as_deref())?;
            let sizes = sizes
                .map(|path| matrix::read_genome_sizes(input(&path)?))
                .transpose()?;
            let mut sources = Vec::new();
            let mut seen = std::collections::HashSet::new();
            for set in &sets {
                let (sample, path) = set
                    .split_once('=')
                    .ok_or_else(|| invalid("each consensus input must be sample=path"))?;
                if path != "-" && !seen.insert(fs::canonicalize(path)?) {
                    return Err(invalid("reused consensus input"));
                }
                let peaks = aliases.features(Path::new(path))?;
                if let Some(sizes) = &sizes {
                    validate_feature_bounds(&peaks, sizes)?;
                }
                sources.push((sample, peaks));
            }
            let peaks = peaks::consensus_peaks(
                sources
                    .iter()
                    .map(|(sample, features)| (*sample, features.as_slice())),
                min_samples,
            )?;
            output(&out, |writer| {
                for peak in peaks {
                    writeln!(
                        writer,
                        "{}\t{}\t{}\t{}:{}-{}\t{}",
                        peak.contig,
                        peak.start,
                        peak.end,
                        peak.contig,
                        peak.start,
                        peak.end,
                        peak.sample_support
                    )?;
                }
                Ok(())
            })?;
        }
        Command::AnnotatePeaks {
            contig_aliases,
            input: path,
            genes,
            sizes,
            out,
            upstream,
        } => {
            let context = ReferenceContext::read(contig_aliases.as_deref())?;
            let features = context.features(&path)?;
            let sizes = matrix::read_genome_sizes(input(&sizes)?)?;
            let annotations =
                annotation::annotate(&features, context.bed6(&genes)?, &sizes, upstream)?;
            output(&out, |writer| annotation::write_tsv(&annotations, writer))?;
        }
        Command::GeneActivity {
            scoring,
            contig_aliases,
            input: cache_path,
            genes,
            sizes,
            out,
            region,
            upstream,
            counting,
        } => {
            let cache = Cache::open(cache_path)?;
            let sizes = matrix::read_genome_sizes(input(&sizes)?)?;
            checked_sizes(&cache, &sizes)?;
            let region = match region {
                GeneRegion::GeneBody => ActivityRegion::GeneBody,
                GeneRegion::Promoter => ActivityRegion::Promoter,
                GeneRegion::GeneBodyPlusPromoter => ActivityRegion::GeneBodyAndPromoter,
            };
            let context = ReferenceContext::read(contig_aliases.as_deref())?;
            if scoring.enabled() {
                if counting != CountingStrategy::Insertion {
                    return Err(invalid(
                        "weighted gene activity requires --counting insertion",
                    ));
                }
                return write_directory(&out, |directory| {
                    let mut writer = BufWriter::new(File::create(directory.join("activity.mtx"))?);
                    let features = gene_activity::write_scores(
                        &cache,
                        context.bed6(&genes)?,
                        &sizes,
                        region,
                        upstream,
                        &scoring,
                        &mut writer,
                    )?;
                    writer.flush()?;
                    write_features(&directory.join("gene_regions.bed"), &features)?;
                    output(&directory.join("activity_metadata.json"), |writer| {
                        scoring.write_metadata(writer, region, upstream)
                    })?;
                    output(&directory.join("barcodes.tsv"), |writer| {
                        for barcode in cache.barcode_names() {
                            writeln!(writer, "{barcode}")?;
                        }
                        Ok(())
                    })
                });
            }
            let features = gene_activity::regions(context.bed6(&genes)?, &sizes, region, upstream)?;
            check_regions(&cache, &features, "gene activity")?;
            let matrix = matrix::from_cache(
                &cache,
                &features,
                &MatrixOptions {
                    counting,
                    weight_by_support: false,
                    coordinates: cache.metadata().coordinate_state,
                },
                None,
                Default::default(),
            )?;
            write_directory(&out, |directory| {
                output(&directory.join("activity.mtx"), |writer| {
                    matrix.write_matrix_market(writer)
                })?;
                write_features(&directory.join("gene_regions.bed"), matrix.features())?;
                output(&directory.join("barcodes.tsv"), |writer| {
                    for barcode in matrix.barcodes() {
                        writeln!(writer, "{barcode}")?;
                    }
                    Ok(())
                })
            })?;
        }
        Command::FragmentStats(files) => {
            let mut lengths = std::collections::BTreeMap::<u64, (u64, u64)>::new();
            for fragment in records(&files.input)? {
                let fragment = fragment?;
                let (rows, support) = lengths.entry(fragment.end - fragment.start).or_default();
                *rows = rows
                    .checked_add(1)
                    .ok_or_else(|| invalid("fragment row count overflow"))?;
                *support = support
                    .checked_add(fragment.support)
                    .ok_or_else(|| invalid("read support count overflow"))?;
            }
            output(&files.output, |writer| {
                writeln!(writer, "length\tfragment_rows\tread_support")?;
                for (length, (rows, support)) in lengths {
                    writeln!(writer, "{length}\t{rows}\t{support}")?;
                }
                Ok(())
            })?;
        }
        Command::Qc {
            qc_profile,
            contig_aliases,
            input: path,
            out,
            peaks,
            blacklist,
            tss,
            tss_cohort,
            sizes,
            mitochondrial_contigs,
            tss_center_radius,
            tss_flank_start,
            tss_flank_end,
        } => {
            let cache = Cache::open(path)?;
            let aliases = ReferenceContext::read(contig_aliases.as_deref())?;
            let peaks = peaks.map(|path| aliases.features(&path)).transpose()?;
            let blacklist = blacklist.map(|path| aliases.features(&path)).transpose()?;
            if let Some(features) = &peaks {
                check_regions(&cache, features, "peaks")?;
            }
            if let Some(features) = &blacklist {
                check_regions(&cache, features, "blacklist")?;
            }
            let mut options = QcOptions::new(cache.metadata().coordinate_state);
            options.deduplication = cache.deduplication();
            options.profile = qc_profile;
            options.tss_cohort = tss_cohort
                .as_deref()
                .map(qc::read_barcode_list)
                .transpose()?;
            if !mitochondrial_contigs.is_empty() {
                options.mitochondrial_contigs = mitochondrial_contigs;
            }
            let sizes = sizes
                .map(|path| matrix::read_genome_sizes(input(&path)?))
                .transpose()?;
            if let Some(sizes) = &sizes {
                checked_sizes(&cache, sizes)?;
                for features in peaks.iter().chain(&blacklist) {
                    validate_feature_bounds(features, sizes)?;
                }
            }
            mitochondrial(&cache, sizes.as_deref(), &options.mitochondrial_contigs)?;
            let tss = if let (Some(tss), Some(sizes)) = (tss, sizes) {
                let sites = aliases.tss(&tss)?;
                reference::check_overlap(&cache, sites.iter().map(|f| f.contig.as_str()), "TSS")?;
                Some(TssIndex::new(
                    &sites,
                    &sizes,
                    TssOptions {
                        center_radius: tss_center_radius
                            .unwrap_or(qc_profile.windows().center_radius),
                        flank_start: tss_flank_start.unwrap_or(qc_profile.windows().flank_start),
                        flank_end: tss_flank_end.unwrap_or(qc_profile.windows().flank_end),
                    },
                )?)
            } else {
                None
            };
            let report = qc::compute_cache(
                &cache,
                peaks.as_deref(),
                blacklist.as_deref(),
                &options,
                tss.as_ref(),
            )?;
            write_directory(&out, |directory| {
                write_qc(directory, &report, cache.metadata())
            })?;
        }
        Command::FilterCells {
            files,
            min_fragments,
        } => {
            let cache = Cache::open(files.input)?;
            let keep = cache
                .barcode_names()
                .iter()
                .enumerate()
                .filter_map(|(i, name)| {
                    (cache.by_cell_id(i).len() as u64 >= min_fragments).then_some(name.as_str())
                })
                .collect::<std::collections::HashSet<_>>();
            Cache::write_declared(
                files.output,
                cache.metadata(),
                cache
                    .fragments()
                    .filter(|f| keep.contains(f.barcode))
                    .map(|f| Ok(f.to_owned())),
                cache.identity(),
                64 * 1024 * 1024,
                true,
                cache.deduplication(),
            )?;
        }
        Command::SelectFeatures {
            files,
            min_count,
            min_cells,
        } => {
            let matrix = normalization::read_mex_limited(&files.input, limits)?;
            let mut sums = vec![(0u64, 0usize); matrix.features().len()];
            for (&row, &count) in matrix.view().indices().iter().zip(matrix.values()) {
                let row = row as usize;
                sums[row].0 = sums[row]
                    .0
                    .checked_add(count)
                    .ok_or_else(|| invalid("feature count overflow"))?;
                sums[row].1 += 1;
            }
            output(&files.output, |writer| {
                writeln!(writer, "feature_id\tcount\taccessible_cells")?;
                for (feature, (count, cells)) in matrix.features().iter().zip(sums) {
                    if count >= min_count && cells >= min_cells {
                        writeln!(writer, "{}\t{count}\t{cells}", feature.id)?;
                    }
                }
                Ok(())
            })?;
        }
        Command::Tfidf {
            input: path,
            out,
            method,
            scale,
            idf,
        } => {
            let matrix = normalization::read_mex_limited(&path, limits)?;
            let normalized = if let Some(idf) = idf {
                let parameters = TfidfParameters::read(input(&idf)?)?;
                normalization::tfidf_with_parameters(&matrix, &parameters)?
            } else {
                normalization::tfidf(&matrix, &TfidfOptions { method, scale })?
            };
            normalized.write_mex(&out)?;
        }
        Command::ImportMatrix(mut options) => {
            options.max_entries = limits.max_entries;
            options.max_axis_len = limits.max_axis_len;
            kira_atac::tenx::import(*options)?;
        }
        Command::ExportMatrix { input, out, format } => {
            let m = normalization::read_mex_limited(&input, limits)?;
            let gex = input.join("gex");
            write_directory(&out, |dir| {
                kira_atac::tenx::export(&m, format, dir, gex.exists().then_some(gex.as_path()))
            })?;
        }
        Command::Interchange(mut options) => {
            options.max_entries = limits.max_entries;
            options.max_axis = limits.max_axis_len;
            kira_atac::interchange::convert(*options)?;
        }
        Command::FitLsi {
            input,
            model,
            components,
            method,
            scale,
            seed,
            max_iterations,
            oversampling,
            tolerance,
            memory_limit,
        } => {
            if model.extension().is_some_and(|x| x == "gz") {
                return Err(invalid("use an uncompressed .kmp file"));
            }
            let counts = normalization::read_mex_limited(&input, limits)?;
            let model_data = kira_atac::projection::fit(
                &counts,
                &TfidfOptions { method, scale },
                &LsiOptions {
                    components,
                    seed,
                    max_iterations,
                    oversampling,
                    tolerance,
                    memory_limit,
                    allow_unconverged: false,
                },
            )?;
            output(&model, |writer| Ok(model_data.write(writer)?))?;
        }
        Command::Project {
            input,
            model,
            out,
            memory_limit,
        } => {
            let model = kira_matrix::ProjectionModel::read(
                io::BufReader::new(File::open(model)?),
                memory_limit as u64,
            )?;
            let matrix = normalization::read_mex_limited(&input, limits)?;
            write_directory(&out, |dir| {
                output(&dir.join("embeddings.tsv"), |writer| {
                    kira_atac::projection::project(&model, &matrix, memory_limit, writer)
                })
            })?;
        }
        Command::Lsi {
            counts,
            method,
            scale,
            allow_unconverged,
            input: path,
            out,
            components,
            seed,
            max_iterations,
            tolerance,
            oversampling,
            memory_limit,
        } => {
            let options = LsiOptions {
                components,
                seed,
                max_iterations,
                tolerance,
                oversampling,
                memory_limit,
                allow_unconverged,
            };
            let result = if counts {
                normalization::lsi_counts(
                    &normalization::read_mex_limited(&path, limits)?,
                    &TfidfOptions { method, scale },
                    &options,
                )?
            } else {
                normalization::lsi(
                    &normalization::read_normalized_mex_limited(&path, limits)?,
                    &options,
                )?
            };
            write_directory(&out, |directory| write_lsi(directory, &result))?;
        }
        Command::MotifEnrichment {
            matching,
            background,
            selected,
            occurrences,
            out,
        } => {
            let background = input(&background)?
                .lines()
                .collect::<io::Result<Vec<_>>>()?;
            let selected = input(&selected)?.lines().collect::<io::Result<Vec<_>>>()?;
            let mut rows = input(&occurrences)?.lines();
            if rows.next().transpose()?.as_deref() != Some("peak_id\tmotif_id") {
                return Err(invalid(
                    "expected occurrence TSV header peak_id and motif_id",
                ));
            }
            let mut occurrences = Vec::new();
            for row in rows {
                let row = row?;
                let (peak, motif) = row
                    .split_once('\t')
                    .ok_or_else(|| invalid("expected two occurrence TSV columns"))?;
                occurrences.push(MotifOccurrence {
                    peak_id: peak.to_owned(),
                    motif_id: motif.to_owned(),
                });
            }
            if let Some(path) = &matching.balance_out
                && (path == &out || path.exists())
            {
                return Err(invalid("use a separate new balance output path"));
            }
            let analysis = motifs::analyze(&background, &selected, &occurrences, &matching)?;
            let mut batch = Batch::default();
            let side = matching
                .balance_out
                .as_deref()
                .map(|p| batch.stage(p))
                .transpose()?;
            output(&batch.primary(&out)?, |writer| {
                writeln!(
                    writer,
                    "motif_id\tbackground_peaks\tselected_peaks\tbackground_with_motif\tselected_with_motif\tp_value\tq_value"
                )?;
                for result in &analysis.results {
                    writeln!(
                        writer,
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        result.motif_id,
                        result.background_peaks,
                        result.selected_peaks,
                        result.background_with_motif,
                        result.selected_with_motif,
                        result.p_value,
                        result.q_value
                    )?;
                }
                Ok(())
            })?;
            if let Some(path) = side {
                output(&path, |w| analysis.write_balance(w))?;
            }
            batch.publish()?;
        }
        Command::MergeMatrices {
            allow_legacy,
            input: matrices,
            out,
        } => {
            let mut sources = Vec::new();
            let mut locations = std::collections::HashSet::new();
            for matrix in &matrices {
                let (sample, path) = matrix
                    .split_once('=')
                    .ok_or_else(|| invalid("each matrix input must be sample=path"))?;
                if !locations.insert(fs::canonicalize(path)?) {
                    return Err(invalid("repeated input library path"));
                }
                let matrix = normalization::read_mex_limited(Path::new(path), limits)?;
                require_counts(&matrix, false, allow_legacy)?;
                sources.push((sample, matrix));
            }
            let merged =
                multi_sample::merge(sources.iter().map(|(sample, matrix)| (*sample, matrix)))?;
            write_directory(&out, |directory| {
                merged.matrix.write_mex(&directory.join("counts"))?;
                output(&directory.join("cells.tsv"), |writer| {
                    merged.write_barcodes(writer)
                })
            })?;
        }
        Command::Pseudobulk {
            multiplexed,
            allow_legacy,
            input: path,
            metadata,
            group_by,
            out,
            min_cells,
        } => {
            let matrix = normalization::read_mex_limited(&path, limits)?;
            require_counts(&matrix, false, allow_legacy)?;
            let metadata = Metadata::read(input(&metadata)?, "barcode")?;
            let result = pseudobulk::aggregate_assigned(
                &matrix,
                &metadata,
                &group_by,
                min_cells,
                multiplexed,
            )?;
            write_directory(&out, |directory| {
                result.counts.write_mex(&directory.join("counts"))?;
                output(&directory.join("members.tsv"), |writer| {
                    result.write_members(&matrix, writer)
                })?;
                output(&directory.join("groups.tsv"), |writer| {
                    result.write_groups(writer)
                })
            })?;
        }
        Command::Differential {
            allow_legacy,
            mut design,
            input: path,
            metadata,
            contrast,
            out,
            min_replicates,
            permutations,
            seed,
        } => {
            if design.design_out.as_ref() == Some(&out) || design.counts_out.as_ref() == Some(&out)
            {
                return Err(invalid("design and result paths must differ"));
            }
            let matrix = normalization::read_mex_limited(&path.join("counts"), limits)?;
            require_counts(&matrix, true, allow_legacy)?;
            if design.method == differential::DifferentialMethod::NegativeBinomial
                && matrix.provenance().is_some_and(|p| {
                    p.weight_by_support
                        || matches!(
                            p.counting,
                            CountingStrategy::Coverage | CountingStrategy::Binary
                        )
                })
            {
                return Err(invalid(
                    "negative binomial analysis requires unweighted fragment or insertion counts",
                ));
            }
            let table = fs::read(path.join("groups.tsv"))?;
            match matrix.provenance().and_then(|p| p.groups_sha256.as_deref()) {
                Some(digest) if digest != pseudobulk::groups_digest(&table) => {
                    return Err(invalid("groups.tsv disagrees with pseudobulk counts"));
                }
                None if !allow_legacy => {
                    return Err(invalid("unbound groups.tsv requires --allow-legacy"));
                }
                _ => {}
            }
            let groups = Metadata::read(table.as_slice(), "group_id")?;
            let samples = Metadata::read(input(&metadata)?, "sample_id")?;
            let mut batch = Batch::default();
            design.counts_out = design
                .counts_out
                .as_deref()
                .map(|p| batch.stage(p))
                .transpose()?;
            design.design_out = design
                .design_out
                .as_deref()
                .map(|p| batch.stage(p))
                .transpose()?;
            output(&batch.primary(&out)?, |writer| {
                differential::analyze(
                    &matrix,
                    &groups,
                    &samples,
                    &contrast,
                    &DifferentialOptions {
                        min_replicates,
                        permutations,
                        seed,
                    },
                    &design,
                    writer,
                )
            })?;
            batch.publish()?;
        }
        Command::Matrix {
            blocks,
            deduplication,
            contig_aliases,
            input: path,
            out,
            matrix_type,
            features,
            sizes,
            bin_size,
            counting,
            weight_by_support,
            format,
        } => {
            let cache = Cache::open(path)?;
            let options = MatrixOptions {
                counting,
                weight_by_support,
                coordinates: cache.metadata().coordinate_state,
            };
            let sizes = sizes
                .map(|path| matrix::read_genome_sizes(input(&path)?))
                .transpose()?;
            if let Some(sizes) = &sizes {
                checked_sizes(&cache, sizes)?;
            }
            let matrix = match (matrix_type, features, sizes.as_deref(), bin_size) {
                (MatrixType::Peaks | MatrixType::Custom, Some(features), sizes, None) => {
                    let features =
                        ReferenceContext::read(contig_aliases.as_deref())?.features(&features)?;
                    if let Some(sizes) = sizes {
                        validate_feature_bounds(&features, sizes)?;
                    }
                    check_regions(&cache, &features, "matrix features")?;
                    if matches!(format, MatrixFormat::Mex | MatrixFormat::MatrixMarket) {
                        let spool = matrix::spool_features(
                            &cache,
                            &features,
                            &options,
                            None,
                            blocks,
                            sizes,
                            deduplication,
                        )?;
                        return if matches!(format, MatrixFormat::Mex) {
                            spool.write_mex(&out)
                        } else {
                            output(&out, |w| spool.write_matrix_market(w))
                        };
                    }
                    matrix::from_cache(&cache, &features, &options, None, blocks)?
                }
                (MatrixType::Tiles, None, Some(sizes), Some(width)) => {
                    let tiles = matrix::tiles_from_cache(
                        &cache,
                        sizes,
                        width,
                        &options,
                        blocks,
                        deduplication,
                    )?;
                    return match format {
                        MatrixFormat::Mex => tiles.write_mex(&out),
                        MatrixFormat::Atac | MatrixFormat::Arc => {
                            Err(invalid("10x peak export requires peak features"))
                        }
                        MatrixFormat::MatrixMarket => {
                            output(&out, |w| tiles.write_matrix_market(w))
                        }
                    };
                }
                _ => {
                    return Err(invalid(
                        "peaks and custom matrices require --features, tiles require --sizes and --bin-size",
                    ));
                }
            };
            let matrix = matrix.with_source(&cache, sizes.as_deref(), deduplication)?;
            match format {
                MatrixFormat::Mex => matrix.write_mex(&out)?,
                MatrixFormat::Atac | MatrixFormat::Arc => write_directory(&out, |dir| {
                    kira_atac::tenx::export(
                        &matrix,
                        if matches!(format, MatrixFormat::Atac) {
                            kira_atac::tenx::Profile::Atac
                        } else {
                            kira_atac::tenx::Profile::Arc
                        },
                        dir,
                        None,
                    )
                })?,
                MatrixFormat::MatrixMarket => {
                    output(&out, |writer| matrix.write_matrix_market(writer))?
                }
            }
        }
    }
    Ok(())
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match Hardware::detect().and_then(|_| run(cli.command, cli.limits.read()?)) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("kira-atac: {error}");
            ExitCode::FAILURE
        }
    }
}
