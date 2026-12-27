//! Coordinate-aware exchange with standalone sparse formats and AnnData.
use std::{
    fs::{self, File},
    io::{BufRead, BufReader, BufWriter, Cursor, Read, Write},
    path::{Path, PathBuf},
    process::Command,
};

use clap::{Args, ValueEnum};
use kira_matrix::{
    DuplicatePolicy, Layout, MeasurementValidator, Shape, SparseMatrix, TypedSparseMatrix,
    ZeroPolicy,
    market::{self, MarketMatrix, MarketOptions},
    npz::{self, NpzLimits, NpzStorage},
};
use serde::{Deserialize, Serialize};

use crate::{
    Error, Result,
    fragment::buffered_input,
    matrix::{AccessibilityMatrix, CountingStrategy, Feature, numeric_error, read_bed},
    normalization::{counts_digest, read_mex_limited, read_normalized_mex_limited, verify_lsi},
    provenance,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum Format {
    KiraMex,
    MatrixMarket,
    Npz,
    H5ad,
    Zarr,
    #[value(name = "10x-h5")]
    TenxH5,
}

#[derive(Debug, Args)]
pub struct Interchange {
    #[arg(long, value_enum)]
    from: Format,
    #[arg(long, value_enum)]
    to: Format,
    #[arg(long)]
    input: PathBuf,
    #[arg(long)]
    out: PathBuf,
    /// Ordered BED features for standalone array import.
    #[arg(long, requires = "barcodes")]
    features: Option<PathBuf>,
    /// One barcode per line in exact standalone array column order.
    #[arg(long, requires = "features")]
    barcodes: Option<PathBuf>,
    /// Normalized KIRA MEX to include as X and layers/tfidf in AnnData.
    #[arg(long)]
    tfidf: Option<PathBuf>,
    /// Barcode-keyed QC and sample TSV for AnnData obs.
    #[arg(long)]
    obs: Option<PathBuf>,
    /// Directory with named embeddings.tsv and loadings.tsv.
    #[arg(long)]
    lsi: Option<PathBuf>,
    /// Read raw integer AnnData counts from X by explicit request.
    #[arg(long)]
    use_x: bool,
    /// Python environment for annotated exchange.
    #[arg(long, default_value = "python3")]
    python: PathBuf,
    #[arg(long, default_value_t = 10_000_000)]
    max_entries: usize,
    #[arg(long, default_value_t = 10_000_000)]
    max_axis: usize,
}

impl Format {
    fn standalone(self) -> bool {
        matches!(self, Self::MatrixMarket | Self::Npz)
    }

    fn ann(self) -> bool {
        matches!(self, Self::H5ad | Self::Zarr)
    }

    fn annotated_name(self) -> &'static str {
        match self {
            Self::H5ad => "h5ad",
            Self::Zarr => "zarr",
            Self::TenxH5 => "10x-h5",
            _ => unreachable!("validated annotated format"),
        }
    }
}

#[derive(Serialize, Deserialize)]
struct Axes {
    columns: Vec<String>,
    features: Vec<(String, String, u64, u64)>,
}

impl Axes {
    fn capture(matrix: &AccessibilityMatrix) -> Self {
        Self {
            columns: matrix.barcodes().to_vec(),
            features: matrix
                .features()
                .iter()
                .map(|f| (f.id.clone(), f.contig.clone(), f.start, f.end))
                .collect(),
        }
    }

    fn into_matrix(self, sparse: SparseMatrix<u64, u64>) -> Result<AccessibilityMatrix> {
        if sparse.view().shape()
            != Shape::new(self.features.len() as u64, self.columns.len() as u64)
        {
            return Err(invalid(
                "matrix shape disagrees with ordered peak and barcode axes",
            ));
        }
        let sparse = sparse
            .view()
            .to_layout(Layout::Csc)
            .map_err(numeric_error)?;
        let (offsets, indices, values) = sparse.into_parts();
        let features = self
            .features
            .into_iter()
            .map(|(id, contig, start, end)| Feature {
                id,
                contig,
                start,
                end,
            })
            .collect();
        AccessibilityMatrix::from_compact(features, self.columns, offsets, indices, values)
    }
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn limits(options: &Interchange) -> kira_scio::ReadLimits {
    kira_scio::ReadLimits {
        max_entries: options.max_entries,
        max_axis_len: options.max_axis,
        ..Default::default()
    }
}

fn validate_options(options: &Interchange) -> Result<()> {
    let from_mex = options.from == Format::KiraMex;
    let to_mex = options.to == Format::KiraMex;
    if from_mex == to_mex {
        return Err(invalid("interchange requires KIRA MEX on exactly one side"));
    }
    if options.features.is_some() != options.from.standalone()
        || options.barcodes.is_some() != options.from.standalone()
    {
        return Err(invalid(
            "--features and --barcodes are required for standalone import only",
        ));
    }
    if (options.tfidf.is_some() || options.obs.is_some() || options.lsi.is_some())
        && !(from_mex && options.to.ann())
    {
        return Err(invalid("--tfidf, --obs and --lsi apply to AnnData export"));
    }
    if options.use_x && !options.from.ann() {
        return Err(invalid("--use-x applies to AnnData import"));
    }
    if options.max_entries == 0 || options.max_axis == 0 {
        return Err(invalid("matrix entry and axis limits must be positive"));
    }
    match options.out.symlink_metadata() {
        Ok(_) => Err(invalid("interchange output already exists")),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(error) => Err(error.into()),
    }
}

fn npz_counts(path: &Path, options: &Interchange) -> Result<SparseMatrix<u64, u64>> {
    let limits = NpzLimits {
        max_entries: options.max_entries,
        max_segments: options.max_axis,
        ..Default::default()
    };
    let matrix = npz::read_npz_checked(
        File::open(path)?,
        limits,
        DuplicatePolicy::Reject,
        ZeroPolicy::Keep,
        MeasurementValidator::Counts,
    )
    .map_err(numeric_error)?;
    match matrix {
        TypedSparseMatrix::U8(matrix) => matrix.cast_into().map_err(numeric_error),
        TypedSparseMatrix::U16(matrix) => matrix.cast_into().map_err(numeric_error),
        TypedSparseMatrix::U32(matrix) => matrix.cast_into().map_err(numeric_error),
        TypedSparseMatrix::U64(matrix) => Ok(matrix),
        TypedSparseMatrix::I32(matrix) => matrix.cast_into().map_err(numeric_error),
        TypedSparseMatrix::I64(matrix) => matrix.cast_into().map_err(numeric_error),
        _ => Err(invalid("raw counts require integer NPZ values")),
    }
}

fn market_counts(path: &Path, options: &Interchange) -> Result<SparseMatrix<u64, u64>> {
    let mut reader = buffered_input(File::open(path)?)?;
    let mut banner = String::new();
    (&mut reader).take(128).read_line(&mut banner)?;
    if !banner.ends_with('\n')
        || !banner
            .split_ascii_whitespace()
            .map(str::to_ascii_lowercase)
            .eq([
                "%%matrixmarket",
                "matrix",
                "coordinate",
                "integer",
                "general",
            ])
    {
        return Err(invalid(
            "raw counts require general coordinate integer Matrix Market",
        ));
    }
    let matrix = market::read_matrix_market_checked(
        Cursor::new(banner.into_bytes()).chain(reader),
        MarketOptions {
            layout: Layout::Csc,
            duplicates: DuplicatePolicy::Reject,
            zeros: ZeroPolicy::Keep,
            max_entries: options.max_entries,
            max_major_dimension: options.max_axis,
        },
        MeasurementValidator::Counts,
    )
    .map_err(numeric_error)?;
    match matrix {
        MarketMatrix::Unsigned(matrix) => Ok(matrix),
        _ => Err(invalid("expected unsigned Matrix Market counts")),
    }
}

fn standalone_import(options: &Interchange) -> Result<AccessibilityMatrix> {
    let sparse = match options.from {
        Format::MatrixMarket => market_counts(&options.input, options)?,
        Format::Npz => npz_counts(&options.input, options)?,
        _ => unreachable!("validated standalone format"),
    };
    let column_path = options.barcodes.as_deref().expect("validated barcode path");
    let feature_path = options.features.as_deref().expect("validated feature path");
    let columns = buffered_input(File::open(column_path)?)?
        .lines()
        .take(options.max_axis.saturating_add(1))
        .collect::<std::io::Result<Vec<_>>>()?;
    let features = read_bed(buffered_input(File::open(feature_path)?)?)?;
    if columns.len() > options.max_axis || features.len() > options.max_axis {
        return Err(invalid("standalone axes exceed --max-axis"));
    }
    Axes {
        columns,
        features: features
            .into_iter()
            .map(|f| (f.id, f.contig, f.start, f.end))
            .collect(),
    }
    .into_matrix(sparse)
}

fn parent(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."))
}

fn standalone_export(options: &Interchange, matrix: &AccessibilityMatrix) -> Result<()> {
    let mut tmp = tempfile::NamedTempFile::new_in(parent(&options.out))?;
    match options.to {
        Format::Npz => {
            npz::write_npz(tmp.as_file_mut(), matrix.view(), NpzStorage::Csc)
                .map_err(numeric_error)?;
        }
        Format::MatrixMarket => {
            let mut writer = BufWriter::new(tmp.as_file_mut());
            if options.out.extension().is_some_and(|ext| ext == "gz") {
                let mut gzip =
                    flate2::write::GzEncoder::new(writer, flate2::Compression::default());
                market::write_matrix_market(&mut gzip, matrix.view()).map_err(numeric_error)?;
                gzip.finish()?.flush()?;
            } else {
                market::write_matrix_market(&mut writer, matrix.view()).map_err(numeric_error)?;
                writer.flush()?;
            }
        }
        _ => unreachable!("validated standalone format"),
    }
    tmp.persist_noclobber(&options.out)
        .map_err(|error| error.error)?;
    Ok(())
}

const ADAPTER: &str = include_str!("../scripts/interchange_anndata.py");
const MANIFEST: &str = "matrix_metadata.json";

fn python(
    options: &Interchange,
    direction: &str,
    format: Format,
    transport: &Path,
    external: &Path,
) -> Result<()> {
    let mut cmd = Command::new(&options.python);
    cmd.args(["-I", "-c", ADAPTER, direction, format.annotated_name()])
        .arg(transport)
        .arg(external)
        .arg(options.max_entries.to_string())
        .arg(options.max_axis.to_string());
    for (option, value) in [("--obs", &options.obs), ("--lsi", &options.lsi)] {
        if let Some(value) = value {
            cmd.arg(option).arg(value);
        }
    }
    if options.use_x {
        cmd.arg("--use-x");
    }
    let status = cmd.status().map_err(|error| {
        invalid(format!(
            "could not launch interchange Python {}: {error}",
            options.python.display()
        ))
    })?;
    if !status.success() {
        return Err(invalid(format!(
            "matrix interchange adapter failed ({status})"
        )));
    }
    Ok(())
}

fn copy_optional(source: PathBuf, target: PathBuf) -> Result<()> {
    match fs::copy(source, target) {
        Ok(_) => Ok(()),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(error) => Err(error.into()),
    }
}

fn annotated_import(options: &Interchange) -> Result<AccessibilityMatrix> {
    let tmp = tempfile::tempdir_in(parent(&options.out))?;
    python(options, "import", options.from, tmp.path(), &options.input)?;
    let axes: Axes =
        serde_json::from_reader(BufReader::new(File::open(tmp.path().join("axes.json"))?))
            .map_err(numeric_error)?;
    let mut result = axes.into_matrix(npz_counts(&tmp.path().join("counts.npz"), options)?)?;
    result.provenance = provenance::read(
        tmp.path(),
        result.features(),
        result.barcodes(),
        "raw_counts",
    )?;
    Ok(result)
}

fn annotated_export(options: &Interchange, matrix: &AccessibilityMatrix) -> Result<()> {
    if options.to == Format::TenxH5
        && !matrix.provenance().is_some_and(|p| {
            p.counting == CountingStrategy::Insertion
                && p.deduplication == provenance::Deduplication::Collapsed
                && p.coordinate_state == "tn5-adjusted"
                && !p.weight_by_support
                && !p.pseudobulk
        })
    {
        return Err(invalid(
            "10x HDF5 export requires unweighted insertion counts from collapsed fragments",
        ));
    }
    let digest = (options.tfidf.is_some() || options.lsi.is_some()).then(|| counts_digest(matrix));
    let normalized = if let Some(path) = &options.tfidf {
        let normalized = read_normalized_mex_limited(path, limits(options))?;
        if matrix.barcodes() != normalized.barcodes() || matrix.features() != normalized.features()
        {
            return Err(invalid("TF-IDF and raw MEX have different ordered axes"));
        }
        normalized.verify_counts(matrix, digest.as_deref().expect("requested digest"))?;
        let metadata = provenance::read(path, matrix.features(), matrix.barcodes(), "normalized")?;
        if matrix.provenance() != metadata.as_ref() {
            return Err(invalid(
                "TF-IDF and raw MEX have different count provenance",
            ));
        }
        Some(normalized)
    } else {
        None
    };
    let tmp = tempfile::tempdir_in(parent(&options.out))?;
    if let Some(dir) = &options.lsi {
        fs::copy(
            dir.join("lsi_metadata.json"),
            tmp.path().join("lsi_metadata.json"),
        )?;
        verify_lsi(
            dir,
            &tmp.path().join("lsi_metadata.json"),
            matrix,
            digest.as_deref().expect("requested digest"),
            normalized.as_ref(),
        )?;
    }
    let mut writer = BufWriter::new(File::create(tmp.path().join("axes.json"))?);
    serde_json::to_writer(&mut writer, &Axes::capture(matrix)).map_err(numeric_error)?;
    writer.flush()?;
    npz::write_npz(
        File::create(tmp.path().join("counts.npz"))?,
        matrix.view(),
        NpzStorage::Csc,
    )
    .map_err(numeric_error)?;
    copy_optional(options.input.join(MANIFEST), tmp.path().join(MANIFEST))?;
    if let (Some(path), Some(normalized)) = (&options.tfidf, normalized) {
        npz::write_npz(
            File::create(tmp.path().join("tfidf.npz"))?,
            normalized.view(),
            NpzStorage::Csc,
        )
        .map_err(numeric_error)?;
        copy_optional(path.join(MANIFEST), tmp.path().join("tfidf_metadata.json"))?;
        copy_optional(
            path.join("tfidf_parameters.tsv"),
            tmp.path().join("tfidf_parameters.tsv"),
        )?;
    }
    let staged = tmp.path().join("output");
    python(options, "export", options.to, tmp.path(), &staged)?;
    if options.to == Format::Zarr {
        fs::rename(&staged, &options.out)?;
    } else {
        fs::hard_link(&staged, &options.out)?;
    }
    Ok(())
}

pub fn convert(options: Interchange) -> Result<()> {
    validate_options(&options)?;
    if options.to == Format::KiraMex {
        let result = if options.from.standalone() {
            standalone_import(&options)?
        } else {
            annotated_import(&options)?
        };
        return result.write_mex(&options.out);
    }
    let matrix = read_mex_limited(&options.input, limits(&options))?;
    if matrix.values().len() > options.max_entries
        || matrix.features().len().max(matrix.barcodes().len()) > options.max_axis
    {
        return Err(invalid("input exceeds the interchange size limits"));
    }
    if options.to.standalone() {
        standalone_export(&options, &matrix)
    } else {
        annotated_export(&options, &matrix)
    }
}
