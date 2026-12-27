//! Command declarations and argument groups.
use super::*;
#[derive(Parser)]
#[command(
    version,
    about = "Process ATAC-seq fragments and chromatin accessibility data"
)]
pub(super) struct Cli {
    #[command(flatten)]
    pub(super) limits: limits::ResourceLimits,
    #[command(subcommand)]
    pub(super) command: Command,
}

#[derive(Subcommand)]
pub(super) enum Command {
    /// Import, quality-control, filter and analyze a single fragment library.
    Run(Box<RunFiles>),
    /// Select wells above the largest independently measured empty-well depth.
    CallWells {
        /// Single target library with library, barcode and nuclear_pairs columns.
        #[arg(long)]
        input: PathBuf,
        /// Physically empty wells from independent libraries in the same format.
        #[arg(long)]
        empty_wells: PathBuf,
        #[arg(long)]
        out: PathBuf,
    },
    /// Call barcodes from fragments or per-barcode peak counts.
    CallCells {
        #[arg(long)]
        input: PathBuf,
        /// Input is a cells.tsv count table instead of fragments.
        #[arg(long, conflicts_with_all=["sizes","peaks"])]
        barcode_counts: bool,
        #[arg(long, required_unless_present = "barcode_counts")]
        sizes: Option<PathBuf>,
        #[arg(long, required_unless_present = "barcode_counts")]
        peaks: Option<PathBuf>,
        #[arg(long)]
        out: PathBuf,
        #[command(flatten)]
        policy: qc::CallingPolicy,
    },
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
        /// Publish a JSON completion record last for a named output set.
        #[arg(long)]
        completion_manifest: Option<PathBuf>,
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
        /// Read grouped Tn5-adjusted, duplicate-collapsed TSV instead of KATAC.
        #[arg(long)]
        adjusted_fragments: bool,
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
        /// Publish a JSON completion record last for a named output set.
        #[arg(long)]
        completion_manifest: Option<PathBuf>,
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
        /// Publish a JSON completion record last for a named output set.
        #[arg(long)]
        completion_manifest: Option<PathBuf>,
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
        /// Count unsorted TSV fragments directly, declaring their coordinate state.
        #[arg(long, value_enum, requires_all=["sizes","features"], conflicts_with_all=["deduplication","bin_size","threads","block_cells"])]
        fragment_coordinates: Option<CoordinateState>,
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
pub(super) struct RunFiles {
    #[arg(long, value_enum, default_value = "native")]
    pub(super) qc_profile: qc::Profile,
    #[command(flatten)]
    pub(super) blocks: matrix::Blocks,
    #[command(flatten)]
    pub(super) stream: StreamOptions,
    #[arg(long, value_enum, default_value = "unknown")]
    pub(super) deduplication: Deduplication,
    #[arg(long)]
    pub(super) contig_aliases: Option<PathBuf>,
    #[command(flatten)]
    pub(super) cell_filters: qc::CellFilters,
    #[arg(long)]
    pub(super) fragments: PathBuf,
    #[arg(long)]
    pub(super) sample: String,
    #[arg(long)]
    pub(super) library: String,
    #[arg(long)]
    pub(super) reference: String,
    #[arg(long)]
    pub(super) reference_fasta: Option<PathBuf>,
    #[arg(long, default_value = "unknown")]
    pub(super) coordinates: CoordinateState,
    #[arg(long)]
    pub(super) sizes: PathBuf,
    #[arg(long)]
    pub(super) peaks: PathBuf,
    #[arg(long)]
    pub(super) blacklist: Option<PathBuf>,
    #[arg(long)]
    pub(super) tss: Option<PathBuf>,
    #[arg(long, requires = "tss")]
    pub(super) tss_cohort: Option<PathBuf>,
    #[arg(long, default_value_t = 1)]
    pub(super) min_fragments: u64,
    #[arg(long, requires = "tss")]
    pub(super) min_tss_enrichment: Option<f64>,
    #[arg(long, default_value = "fragment")]
    pub(super) counting: CountingStrategy,
    #[arg(long)]
    pub(super) tfidf: bool,
    #[arg(long)]
    pub(super) lsi_components: Option<usize>,
    #[arg(long)]
    pub(super) out: PathBuf,
}

#[derive(Args)]
pub(super) struct SortFiles {
    #[command(flatten)]
    pub(super) files: Files,
    /// Approximate fragment payload budget per sorted run in bytes.
    #[arg(long, default_value_t = 64 * 1024 * 1024)]
    pub(super) run_bytes: usize,
    #[arg(long)]
    pub(super) temp_dir: Option<PathBuf>,
}

#[derive(Args)]
pub(super) struct Files {
    /// Input file. Use '-' for supported stdin-consuming operations.
    #[arg(long)]
    pub(super) input: PathBuf,
    /// Output file. Use '-' for stdout or a .gz suffix for gzip.
    #[arg(long, alias = "out")]
    pub(super) output: PathBuf,
}

#[derive(Clone, ValueEnum)]
pub(super) enum CoverageKind {
    Fragment,
    Insertion,
}

#[derive(Clone, ValueEnum)]
pub(super) enum GeneRegion {
    GeneBody,
    Promoter,
    GeneBodyPlusPromoter,
}

#[derive(Clone, ValueEnum)]
pub(super) enum MatrixType {
    Peaks,
    Custom,
    Tiles,
}

#[derive(Clone, ValueEnum)]
pub(super) enum MatrixFormat {
    #[value(name = "kira-mex", alias = "10x")]
    Mex,
    #[value(name = "10x-atac")]
    Atac,
    #[value(name = "10x-arc")]
    Arc,
    MatrixMarket,
}

#[derive(Args)]
pub(super) struct StreamOptions {
    /// Budget in bytes for each external sort run.
    #[arg(long,default_value_t=64*1024*1024)]
    pub(super) sort_memory: usize,
    /// Require full cache order including strand and support tie breaks.
    #[arg(long)]
    pub(super) sorted: bool,
}
