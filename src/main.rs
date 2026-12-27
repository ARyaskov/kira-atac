use clap::{Args, Parser, Subcommand, ValueEnum};
use flate2::{Compression, write::GzEncoder};
use kira_atac::{
    Error, Hardware, Result,
    alignment::{AlignmentOptions, read_alignments_with_report},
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
    pseudobulk::{self, Metadata},
    qc::{self, QcOptions, TssIndex, TssOptions},
};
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
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Import, quality-control, filter and analyze a single fragment library.
    Run(RunFiles),
    /// Validate a fragment TSV or an explicitly selected KATAC cache.
    Validate {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        cache: bool,
    },
    /// Import a single sample and library into an indexed KATAC cache.
    ImportFragments {
        #[command(flatten)]
        files: Files,
        #[arg(long)]
        sample: String,
        #[arg(long)]
        library: String,
        /// Assembly identity label for this library.
        #[arg(long)]
        reference: String,
        /// Optional contig bounds from a genome-sizes file.
        #[arg(long)]
        sizes: Option<PathBuf>,
        #[arg(long, default_value = "unknown")]
        coordinates: CoordinateState,
    },
    /// Export KATAC fragments as TSV.
    ExportFragments(Files),
    /// Report cache metadata and the row count.
    Inspect {
        #[arg(long)]
        input: PathBuf,
    },
    /// Query a cache by half-open interval or barcode.
    Query {
        #[command(flatten)]
        files: Files,
        #[arg(long, conflicts_with = "barcode", required_unless_present = "barcode")]
        contig: Option<String>,
        #[arg(long, requires = "contig", requires = "end")]
        start: Option<u64>,
        #[arg(long, requires = "contig", requires = "start")]
        end: Option<u64>,
        #[arg(long)]
        barcode: Option<String>,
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
    /// Call enriched fixed-width insertion windows from a KATAC cache.
    CallPeaks {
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
        /// Input identified as sample=path. Repeat for each independent sample.
        #[arg(long, required = true)]
        input: Vec<String>,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value_t = 2)]
        min_samples: usize,
    },
    /// Annotate peaks with overlap and nearest-TSS relationships.
    AnnotatePeaks {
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
        #[arg(long)]
        sizes: Option<PathBuf>,
        #[arg(long, value_delimiter = ',')]
        mitochondrial_contigs: Vec<String>,
        #[arg(long, default_value_t = 50)]
        tss_center_radius: u64,
        #[arg(long, default_value_t = 900)]
        tss_flank_start: u64,
        #[arg(long, default_value_t = 1000)]
        tss_flank_end: u64,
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
    /// Compute sparse latent semantic indexing from a normalized matrix.
    Lsi {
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
        #[arg(long, default_value_t = 1e-6)]
        tolerance: f64,
        #[arg(long, default_value_t = 8)]
        oversampling: usize,
        /// Numerical workspace limit in bytes, separate from the input sparse matrix.
        #[arg(long, default_value_t = 1024 * 1024 * 1024)]
        memory_limit: usize,
    },
    /// Test motif presence enrichment in selected peaks against a peak universe.
    MotifEnrichment {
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
        /// Input identified as sample=path. Repeat for each distinct sample.
        #[arg(long, required = true)]
        input: Vec<String>,
        #[arg(long)]
        out: PathBuf,
    },
    /// Sum raw counts by independent sample and optional metadata strata.
    Pseudobulk {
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
    /// Compare two conditions using one pseudobulk column per independent sample.
    Differential {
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
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long = "type", value_enum)]
        matrix_type: MatrixType,
        #[arg(long, conflicts_with = "sizes")]
        features: Option<PathBuf>,
        #[arg(long)]
        sizes: Option<PathBuf>,
        #[arg(long, requires = "sizes")]
        bin_size: Option<u64>,
        #[arg(long, default_value = "fragment")]
        counting: CountingStrategy,
        #[arg(long)]
        weight_by_support: bool,
        #[arg(long, value_enum, default_value = "10x")]
        format: MatrixFormat,
    },
}

#[derive(Args)]
struct RunFiles {
    #[arg(long)]
    fragments: PathBuf,
    #[arg(long)]
    sample: String,
    #[arg(long)]
    library: String,
    #[arg(long)]
    reference: String,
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
    #[arg(long, default_value_t = 1)]
    min_fragments: u64,
    #[arg(long, requires = "tss")]
    min_tss_enrichment: Option<f64>,
    #[arg(long, default_value = "fragment")]
    counting: CountingStrategy,
    #[arg(long)]
    tfidf: bool,
    #[arg(long, requires = "tfidf")]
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
    #[value(name = "10x")]
    Mex,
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

fn output(path: &Path, write_data: impl FnOnce(&mut dyn Write) -> Result<()>) -> Result<()> {
    if path == Path::new("-") {
        let mut writer = BufWriter::new(io::stdout().lock());
        write_data(&mut writer)?;
        writer.flush()?;
        return Ok(());
    }

    let parent = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut temporary = tempfile::NamedTempFile::new_in(parent)?;
    {
        let mut writer = BufWriter::new(temporary.as_file_mut());
        if path.extension().is_some_and(|extension| extension == "gz") {
            let mut gzip = GzEncoder::new(writer, Compression::default());
            write_data(&mut gzip)?;
            writer = gzip.finish()?;
        } else {
            write_data(&mut writer)?;
        }
        writer.flush()?;
    }
    temporary.as_file().sync_all()?;
    temporary
        .persist_noclobber(path)
        .map_err(|error| error.error)?;
    Ok(())
}

fn owned_records(path: &Path) -> Result<Vec<Fragment>> {
    records(path)?.collect()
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

fn write_directory(path: &Path, populate: impl FnOnce(&Path) -> Result<()>) -> Result<()> {
    if path.symlink_metadata().is_ok() {
        return Err(invalid(format!(
            "output directory already exists: {}",
            path.display()
        )));
    }
    let parent = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let stage = tempfile::tempdir_in(parent)?;
    populate(stage.path())?;
    fs::rename(stage.path(), path)?;
    Ok(())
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
            "sample_id\tlibrary_id\tcells\tfragment_rows\tsupporting_pairs"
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
            "{{\"cells\":{cells},\"fragment_rows\":{fragments},\"supporting_pairs\":{support},\"coordinate_state\":\"{}\"}}",
            metadata.coordinate_state
        )?;
        Ok(())
    })?;
    output(&directory.join("report.html"), |writer| {
        writeln!(
            writer,
            "<!doctype html><html lang=\"en\"><meta charset=\"utf-8\"><title>ATAC quality control</title><h1>ATAC quality control</h1><dl><dt>Observed cells</dt><dd>{cells}</dd><dt>Fragment rows</dt><dd>{fragments}</dd><dt>Supporting pairs</dt><dd>{support}</dd></dl><a href=\"cells.tsv\">Per-cell metrics</a></html>"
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
    output(&directory.join("diagnostics.tsv"), |writer| {
        result.write_diagnostics(writer)
    })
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
    let peaks = matrix::read_bed(input(&options.peaks)?)?;
    let blacklist = options
        .blacklist
        .map(|path| matrix::read_bed(input(&path)?))
        .transpose()?;
    validate_feature_bounds(&peaks, &sizes)?;
    if let Some(features) = &blacklist {
        validate_feature_bounds(features, &sizes)?;
    }
    let tss = options
        .tss
        .map(|path| {
            TssIndex::new(
                &qc::read_tss_bed(input(&path)?)?,
                &sizes,
                TssOptions::default(),
            )
        })
        .transpose()?;

    write_directory(&options.out, |root| {
        let cache_path = root.join("fragments.katac");
        {
            let fragments = owned_records(&options.fragments)?;
            validate_bounds(fragments.iter().map(FragmentRef::from), &sizes)?;
            Cache::write_new(&cache_path, &metadata, &fragments)?;
        }
        let cache = Cache::open(&cache_path)?;
        let report = qc::compute_from(
            cache.fragments(),
            Some(&peaks),
            blacklist.as_deref(),
            &QcOptions::new(options.coordinates),
            tss.as_ref(),
        )?;
        let qc_dir = root.join("qc");
        fs::create_dir(&qc_dir)?;
        write_qc(&qc_dir, &report, &metadata)?;

        let mut retained = std::collections::HashSet::new();
        output(&qc_dir.join("filtering_reasons.tsv"), |writer| {
            writeln!(writer, "barcode\tstatus")?;
            for cell in &report.cells {
                let decision = if cell.fragments < options.min_fragments {
                    "below_minimum_fragments"
                } else if let Some(minimum) = options.min_tss_enrichment {
                    match cell.tss_enrichment {
                        Some(score) if score >= minimum => "retained",
                        Some(_) => "below_minimum_tss_enrichment",
                        None => "unavailable_tss_enrichment",
                    }
                } else {
                    "retained"
                };
                if decision == "retained" {
                    retained.insert(cell.barcode.as_str());
                }
                writeln!(writer, "{}\t{decision}", cell.barcode)?;
            }
            Ok(())
        })?;
        let counts = matrix::build_from(
            cache
                .fragments()
                .filter(|row| retained.contains(row.barcode)),
            &peaks,
            &MatrixOptions {
                counting: options.counting,
                coordinates: options.coordinates,
                weight_by_support: false,
            },
        )?;
        counts.write_mex(&root.join("matrix"))?;
        if options.tfidf {
            let normalized = normalization::tfidf(&counts, &TfidfOptions::default())?;
            normalized.write_mex(&root.join("normalized"))?;
            if let Some(components) = options.lsi_components {
                let result = normalization::lsi(
                    &normalized,
                    &LsiOptions {
                        components,
                        ..LsiOptions::default()
                    },
                )?;
                let lsi_dir = root.join("lsi");
                fs::create_dir(&lsi_dir)?;
                write_lsi(&lsi_dir, &result)?;
            }
        }
        Ok(())
    })
}

fn run(command: Command) -> Result<()> {
    match command {
        Command::Run(options) => run_workflow(options)?,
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
            files,
            sample,
            library,
            reference,
            sizes,
            coordinates,
        } => {
            let fragments = owned_records(&files.input)?;
            if let Some(sizes) = sizes {
                validate_bounds(
                    fragments.iter().map(FragmentRef::from),
                    &matrix::read_genome_sizes(input(&sizes)?)?,
                )?;
            }
            Cache::write_new(
                files.output,
                &CacheMetadata {
                    sample,
                    library,
                    reference,
                    coordinate_state: coordinates,
                },
                &fragments,
            )?;
        }
        Command::ExportFragments(files) => {
            let cache = Cache::open(files.input)?;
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
        }
        Command::Query {
            files,
            contig,
            start,
            end,
            barcode,
        } => {
            let cache = Cache::open(files.input)?;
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
            let (fragments, report) = read_alignments_with_report(&files.input, &options)?;
            write_fragments(&files.output, fragments)?;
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
            let segments = coverage::build(
                cache.fragments(),
                CoverageOptions {
                    mode,
                    coordinates: cache.metadata().coordinate_state,
                    weight_by_support,
                },
            )?;
            output(&files.output, |writer| {
                coverage::write_bedgraph(&segments, writer)
            })?;
        }
        Command::UnifyPeaks { files, max_gap } => {
            let features = matrix::read_bed(input(&files.input)?)?;
            write_features(&files.output, &coverage::unify_peaks(&features, max_gap)?)?;
        }
        Command::CallPeaks {
            input: path,
            sizes,
            out,
            bin_size,
            max_q,
            min_insertions,
        } => {
            let cache = Cache::open(path)?;
            let sizes = matrix::read_genome_sizes(input(&sizes)?)?;
            let peaks = peaks::call_peaks_from(
                cache.fragments(),
                &sizes,
                &PeakOptions {
                    bin_size,
                    max_q_value: max_q,
                    min_insertions,
                    coordinates: cache.metadata().coordinate_state,
                },
            )?;
            output(&out, |writer| {
                for peak in peaks {
                    writeln!(
                        writer,
                        "{}\t{}\t{}\t{}:{}-{}\t{}\t{}\t{}",
                        peak.contig,
                        peak.start,
                        peak.end,
                        peak.contig,
                        peak.start,
                        peak.end,
                        peak.insertions,
                        peak.p_value,
                        peak.q_value
                    )?;
                }
                Ok(())
            })?;
        }
        Command::ConsensusPeaks {
            input: sets,
            out,
            min_samples,
        } => {
            let mut sources = Vec::new();
            for set in &sets {
                let (sample, path) = set
                    .split_once('=')
                    .ok_or_else(|| invalid("each consensus input must be sample=path"))?;
                sources.push((sample, matrix::read_bed(input(Path::new(path))?)?));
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
            input: path,
            genes,
            sizes,
            out,
            upstream,
        } => {
            let features = matrix::read_bed(input(&path)?)?;
            let sizes = matrix::read_genome_sizes(input(&sizes)?)?;
            let annotations = annotation::annotate(&features, input(&genes)?, &sizes, upstream)?;
            output(&out, |writer| annotation::write_tsv(&annotations, writer))?;
        }
        Command::GeneActivity {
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
            validate_bounds(cache.fragments(), &sizes)?;
            let region = match region {
                GeneRegion::GeneBody => ActivityRegion::GeneBody,
                GeneRegion::Promoter => ActivityRegion::Promoter,
                GeneRegion::GeneBodyPlusPromoter => ActivityRegion::GeneBodyAndPromoter,
            };
            let features = gene_activity::regions(input(&genes)?, &sizes, region, upstream)?;
            let matrix = matrix::build_from(
                cache.fragments(),
                &features,
                &MatrixOptions {
                    counting,
                    weight_by_support: false,
                    coordinates: cache.metadata().coordinate_state,
                },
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
            input: path,
            out,
            peaks,
            blacklist,
            tss,
            sizes,
            mitochondrial_contigs,
            tss_center_radius,
            tss_flank_start,
            tss_flank_end,
        } => {
            let cache = Cache::open(path)?;
            let peaks = peaks
                .map(|path| matrix::read_bed(input(&path)?))
                .transpose()?;
            let blacklist = blacklist
                .map(|path| matrix::read_bed(input(&path)?))
                .transpose()?;
            let mut options = QcOptions::new(cache.metadata().coordinate_state);
            if !mitochondrial_contigs.is_empty() {
                options.mitochondrial_contigs = mitochondrial_contigs;
            }
            let sizes = sizes
                .map(|path| matrix::read_genome_sizes(input(&path)?))
                .transpose()?;
            if let Some(sizes) = &sizes {
                validate_bounds(cache.fragments(), sizes)?;
                for features in peaks.iter().chain(&blacklist) {
                    validate_feature_bounds(features, sizes)?;
                }
            }
            let tss = if let (Some(tss), Some(sizes)) = (tss, sizes) {
                Some(TssIndex::new(
                    &qc::read_tss_bed(input(&tss)?)?,
                    &sizes,
                    TssOptions {
                        center_radius: tss_center_radius,
                        flank_start: tss_flank_start,
                        flank_end: tss_flank_end,
                    },
                )?)
            } else {
                None
            };
            let report = qc::compute_from(
                cache.fragments(),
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
            let mut counts = std::collections::HashMap::<&str, u64>::new();
            for fragment in cache.fragments() {
                let count = counts.entry(fragment.barcode).or_default();
                *count = count
                    .checked_add(1)
                    .ok_or_else(|| invalid("per-cell fragment count overflow"))?;
            }
            let kept = cache
                .fragments()
                .filter(|fragment| counts[fragment.barcode] >= min_fragments)
                .map(|fragment| fragment.to_owned())
                .collect::<Vec<_>>();
            Cache::write_new(files.output, cache.metadata(), &kept)?;
        }
        Command::SelectFeatures {
            files,
            min_count,
            min_cells,
        } => {
            let matrix = normalization::read_mex(&files.input)?;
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
            let matrix = normalization::read_mex(&path)?;
            let normalized = if let Some(idf) = idf {
                let parameters = TfidfParameters::read(input(&idf)?)?;
                normalization::tfidf_with_parameters(&matrix, &parameters)?
            } else {
                normalization::tfidf(&matrix, &TfidfOptions { method, scale })?
            };
            normalized.write_mex(&out)?;
        }
        Command::Lsi {
            input: path,
            out,
            components,
            seed,
            max_iterations,
            tolerance,
            oversampling,
            memory_limit,
        } => {
            let matrix = normalization::read_normalized_mex(&path)?;
            let result = normalization::lsi(
                &matrix,
                &LsiOptions {
                    components,
                    seed,
                    max_iterations,
                    tolerance,
                    oversampling,
                    memory_limit,
                },
            )?;
            write_directory(&out, |directory| write_lsi(directory, &result))?;
        }
        Command::MotifEnrichment {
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
            let results = motifs::motif_enrichment(&background, &selected, &occurrences)?;
            output(&out, |writer| {
                writeln!(
                    writer,
                    "motif_id\tbackground_peaks\tselected_peaks\tbackground_with_motif\tselected_with_motif\tp_value\tq_value"
                )?;
                for result in results {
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
        }
        Command::MergeMatrices {
            input: matrices,
            out,
        } => {
            let mut sources = Vec::new();
            for matrix in &matrices {
                let (sample, path) = matrix
                    .split_once('=')
                    .ok_or_else(|| invalid("each matrix input must be sample=path"))?;
                sources.push((sample, normalization::read_mex(Path::new(path))?));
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
            input: path,
            metadata,
            group_by,
            out,
            min_cells,
        } => {
            let matrix = normalization::read_mex(&path)?;
            let metadata = Metadata::read(input(&metadata)?, "barcode")?;
            let result = pseudobulk::aggregate(&matrix, &metadata, &group_by, min_cells)?;
            write_directory(&out, |directory| {
                result.counts.write_mex(&directory.join("counts"))?;
                output(&directory.join("groups.tsv"), |writer| {
                    result.write_groups(writer)
                })
            })?;
        }
        Command::Differential {
            input: path,
            metadata,
            contrast,
            out,
            min_replicates,
            permutations,
            seed,
        } => {
            let fields = contrast.split(',').collect::<Vec<_>>();
            let &[field, treated, control] = fields.as_slice() else {
                return Err(invalid("contrast requires field,treated,control"));
            };
            if treated == control {
                return Err(invalid("treated and control labels must differ"));
            }
            let matrix = normalization::read_mex(&path.join("counts"))?;
            let groups = Metadata::read(input(&path.join("groups.tsv"))?, "group_id")?;
            let samples = Metadata::read(input(&metadata)?, "sample_id")?;
            let mut observed = std::collections::HashSet::new();
            let mut conditions = Vec::new();
            for group in matrix.barcodes() {
                let sample = groups.value(group, "sample_id")?;
                if !observed.insert(sample) {
                    return Err(invalid(format!(
                        "sample {sample} has multiple pseudobulk columns. Use one stratum per comparison."
                    )));
                }
                match samples.value(sample, field)? {
                    label if label == treated => conditions.push(true),
                    label if label == control => conditions.push(false),
                    label => {
                        return Err(invalid(format!(
                            "sample {sample} carries condition {label} outside the contrast"
                        )));
                    }
                }
            }
            let results = differential::test(
                &matrix,
                &conditions,
                &DifferentialOptions {
                    min_replicates,
                    permutations,
                    seed,
                },
            )?;
            output(&out, |writer| differential::write_tsv(&results, writer))?;
        }
        Command::Matrix {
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
            let matrix = match (matrix_type, features, sizes, bin_size) {
                (MatrixType::Peaks | MatrixType::Custom, Some(features), None, None) => {
                    matrix::build_from(
                        cache.fragments(),
                        &matrix::read_bed(input(&features)?)?,
                        &options,
                    )?
                }
                (MatrixType::Tiles, None, Some(sizes), Some(width)) => matrix::build_tiles_from(
                    cache.fragments(),
                    &matrix::read_genome_sizes(input(&sizes)?)?,
                    width,
                    &options,
                )?,
                _ => {
                    return Err(invalid(
                        "peaks and custom matrices require --features, tiles require --sizes and --bin-size",
                    ));
                }
            };
            match format {
                MatrixFormat::Mex => matrix.write_mex(&out)?,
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
    match Hardware::detect().and_then(|_| run(cli.command)) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("kira-atac: {error}");
            ExitCode::FAILURE
        }
    }
}
