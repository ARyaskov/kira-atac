//! Coordinate-aware exchange with standalone sparse formats and AnnData.
#[cfg(feature = "native-anndata")]
mod native;
use std::{
    fs::{self, File},
    io::{BufRead, BufReader, BufWriter, Cursor, Read, Write},
    path::{Path, PathBuf},
    process::{Child, Command, Stdio},
};

use clap::{Args, ValueEnum};
use kira_matrix::{
    DuplicatePolicy, Layout, MeasurementValidator, Shape, SparseMatrix, SparseView,
    TypedSparseMatrix, ZeroPolicy,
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
    /// Export an ATAC peak bundle in the KIRA shared CSC format.
    SharedCache,
    MatrixMarket,
    Npz,
    H5ad,
    Zarr,
    #[value(name = "10x-h5")]
    TenxH5,
}

#[derive(Debug, Args)]
pub struct Interchange {
    /// Use the Rust AnnData backend built with the native-anndata feature.
    #[arg(long)]
    native: bool,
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
    #[arg(skip)]
    pub max_entries: usize,
    #[arg(skip)]
    pub max_axis: usize,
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
        self.into_csc(offsets, indices, values)
    }

    fn into_csc(
        self,
        offsets: Vec<u64>,
        indices: Vec<u32>,
        values: Vec<u64>,
    ) -> Result<AccessibilityMatrix> {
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
    if options.native
        && (!cfg!(feature = "native-anndata") || !(options.from.ann() || options.to.ann()))
    {
        return Err(invalid(
            "--native requires H5AD or Zarr and the native-anndata build feature",
        ));
    }
    let from_mex = options.from == Format::KiraMex;
    let to_mex = options.to == Format::KiraMex;
    if options.from == Format::SharedCache {
        return Err(invalid("shared-cache is export-only"));
    }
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
    integer_counts(matrix)
}

fn integer_counts(matrix: TypedSparseMatrix) -> Result<SparseMatrix<u64, u64>> {
    match matrix {
        TypedSparseMatrix::U8(matrix) => matrix.cast_into().map_err(numeric_error),
        TypedSparseMatrix::U16(matrix) => matrix.cast_into().map_err(numeric_error),
        TypedSparseMatrix::U32(matrix) => matrix.cast_into().map_err(numeric_error),
        TypedSparseMatrix::U64(matrix) => Ok(matrix),
        TypedSparseMatrix::I32(matrix) => matrix.cast_into().map_err(numeric_error),
        TypedSparseMatrix::I64(matrix) => matrix.cast_into().map_err(numeric_error),
        _ => Err(invalid("raw counts require integer values")),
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
    crate::resources::check_rss()?;
    tmp.persist_noclobber(&options.out)
        .map_err(|error| error.error)?;
    Ok(())
}

const ADAPTER: &str = include_str!("../scripts/interchange_anndata.py");
const MANIFEST: &str = "matrix_metadata.json";

// Private little-endian pipe protocol. A frame contains its shape, number of
// entries, the CSC pointer and row arrays, and one typed value array.
const PIPE_TAG: &[u8; 8] = b"KACSC01\0";

fn write_frame<T: kira_matrix::Value>(
    sink: &mut impl Write,
    view: SparseView<'_, T>,
    encode: impl Fn(T) -> [u8; 8],
) -> Result<()> {
    sink.write_all(PIPE_TAG)?;
    for value in [
        view.shape().rows,
        view.shape().cols,
        view.data().len() as u64,
    ] {
        sink.write_all(&value.to_le_bytes())?;
    }
    for &value in view.indptr() {
        sink.write_all(&value.to_le_bytes())?;
    }
    for &value in view.indices() {
        sink.write_all(&value.to_le_bytes())?;
    }
    for &value in view.data() {
        sink.write_all(&encode(value))?;
    }
    Ok(())
}

fn read_word<const N: usize, T>(
    source: &mut impl Read,
    decode: impl Fn([u8; N]) -> T,
) -> Result<T> {
    let mut bytes = [0; N];
    source.read_exact(&mut bytes)?;
    Ok(decode(bytes))
}

type CountFrame = (usize, usize, Vec<u64>, Vec<u32>, Vec<u64>);

fn read_counts_frame(
    source: &mut impl Read,
    max_axis: usize,
    max_entries: usize,
) -> Result<CountFrame> {
    if read_word(source, |bytes: [u8; 8]| bytes)? != *PIPE_TAG {
        return Err(invalid("invalid sparse transport frame"));
    }
    let mut dimension = |bound| -> Result<usize> {
        usize::try_from(read_word(source, u64::from_le_bytes)?)
            .ok()
            .filter(|&value| value <= bound)
            .ok_or_else(|| invalid("sparse transport dimension exceeds limit"))
    };
    let rows = dimension(max_axis.min(u32::MAX as usize))?;
    let cols = dimension(max_axis.min(usize::MAX - 1))?;
    let nnz = dimension(max_entries)?;
    let offsets = (0..cols + 1)
        .map(|_| read_word(source, u64::from_le_bytes))
        .collect::<Result<_>>()?;
    let indices = (0..nnz)
        .map(|_| read_word(source, u32::from_le_bytes))
        .collect::<Result<_>>()?;
    let values = (0..nnz)
        .map(|_| read_word(source, u64::from_le_bytes))
        .collect::<Result<_>>()?;
    if source.read(&mut [0])? != 0 {
        return Err(invalid("unexpected bytes after sparse transport frame"));
    }
    Ok((rows, cols, offsets, indices, values))
}

fn python(
    options: &Interchange,
    direction: &str,
    format: Format,
    transport: &Path,
    external: &Path,
    tfidf: bool,
) -> Result<Child> {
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
    if tfidf {
        cmd.arg("--tfidf");
    }
    if direction == "export" {
        cmd.stdin(Stdio::piped()).stdout(Stdio::null());
    } else {
        cmd.stdin(Stdio::null()).stdout(Stdio::piped());
    }
    cmd.spawn().map_err(|error| {
        invalid(format!(
            "could not launch interchange Python {}: {error}",
            options.python.display()
        ))
    })
}

fn wait_python(mut child: Child) -> Result<()> {
    let status = child.wait()?;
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
    #[cfg(feature = "native-anndata")]
    if options.native {
        return native::read(options, tmp.path());
    }
    let mut child = python(
        options,
        "import",
        options.from,
        tmp.path(),
        &options.input,
        false,
    )?;
    let frame = {
        let mut pipe = BufReader::new(child.stdout.take().expect("piped matrix output"));
        read_counts_frame(&mut pipe, options.max_axis, options.max_entries)
    };
    wait_python(child)?;
    let (rows, cols, offsets, indices, values) = frame?;
    let axes: Axes =
        serde_json::from_reader(BufReader::new(File::open(tmp.path().join("axes.json"))?))
            .map_err(numeric_error)?;
    if rows != axes.features.len() || cols != axes.columns.len() {
        return Err(invalid(
            "matrix shape disagrees with ordered peak and barcode axes",
        ));
    }
    let mut result = axes.into_csc(offsets, indices, values)?;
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
    #[cfg(feature = "native-anndata")]
    if options.native {
        return native::write(options, tmp.path(), matrix, normalized.as_ref());
    }
    let mut writer = BufWriter::new(File::create(tmp.path().join("axes.json"))?);
    serde_json::to_writer(&mut writer, &Axes::capture(matrix)).map_err(numeric_error)?;
    writer.flush()?;
    copy_optional(options.input.join(MANIFEST), tmp.path().join(MANIFEST))?;
    if let Some(path) = &options.tfidf {
        copy_optional(path.join(MANIFEST), tmp.path().join("tfidf_metadata.json"))?;
        copy_optional(
            path.join("tfidf_parameters.tsv"),
            tmp.path().join("tfidf_parameters.tsv"),
        )?;
    }
    let staged = tmp.path().join("output");
    let mut child = python(
        options,
        "export",
        options.to,
        tmp.path(),
        &staged,
        normalized.is_some(),
    )?;
    let transfer = (|| -> Result<()> {
        let mut pipe = BufWriter::new(child.stdin.take().expect("piped matrix input"));
        write_frame(&mut pipe, matrix.view(), u64::to_le_bytes)?;
        if let Some(ref tfidf) = normalized {
            write_frame(&mut pipe, tfidf.view(), f64::to_le_bytes)?;
        }
        pipe.flush()?;
        Ok(())
    })();
    wait_python(child)?;
    transfer?;
    crate::resources::check_rss()?;
    if options.to == Format::Zarr {
        fs::rename(&staged, &options.out)?;
    } else {
        fs::hard_link(&staged, &options.out)?;
    }
    Ok(())
}

fn shared_export(out: &Path, matrix: &AccessibilityMatrix) -> Result<()> {
    use kira_shared_sc_cache::{SHARED_CACHE_BASENAME, SharedCacheWriteInput, write_shared_cache};
    let counts = matrix
        .values()
        .iter()
        .copied()
        .map(u32::try_from)
        .collect::<std::result::Result<Vec<_>, _>>()
        .map_err(|_| invalid("shared-cache counts must fit u32"))?;
    let ids = matrix
        .features()
        .iter()
        .map(|peak| peak.id.clone())
        .collect::<Vec<_>>();
    let staged = tempfile::tempdir_in(parent(out))?;
    // The shared format calls its first axis genes. Keep the modality explicit
    // in the file name and preserve the corresponding genomic intervals.
    let filename = format!("atac.{SHARED_CACHE_BASENAME}");
    write_shared_cache(
        &staged.path().join(&filename),
        &SharedCacheWriteInput {
            genes: &ids,
            feature_ids: Some(&ids),
            feature_types: Some(&vec!["Peaks".into(); ids.len()]),
            barcodes: matrix.barcodes(),
            col_ptr: matrix.view().indptr(),
            row_idx: matrix.view().indices(),
            values_u32: &counts,
            ..Default::default()
        },
    )
    .map_err(numeric_error)?;
    let mut bed = BufWriter::new(File::create(staged.path().join("peaks.bed"))?);
    for p in matrix.features() {
        writeln!(bed, "{}\t{}\t{}\t{}", p.contig, p.start, p.end, p.id)?;
    }
    bed.flush()?;
    drop(bed);
    provenance::write(
        staged.path(),
        matrix.features(),
        matrix.barcodes(),
        "raw_counts",
        matrix.provenance(),
    )?;
    fs::write(
        staged.path().join("assay.json"),
        serde_json::json!({
            "schema_version":1,"feature_type":"Peaks","matrix":filename,
            "coordinates":"peaks.bed","measurement":"raw_counts"
        })
        .to_string(),
    )?;
    if out.symlink_metadata().is_ok() {
        return Err(invalid("shared-cache output already exists"));
    }
    crate::resources::check_rss()?;
    fs::rename(staged.path(), out)?;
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
    if options.to == Format::SharedCache {
        return shared_export(&options.out, &matrix);
    }
    if options.to.standalone() {
        standalone_export(&options, &matrix)
    } else {
        annotated_export(&options, &matrix)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pipe_frames_preserve_exact_counts_and_reject_bad_lengths() -> Result<()> {
        let matrix: SparseMatrix<u64> = SparseMatrix::new(
            Shape::new(3, 2),
            Layout::Csc,
            vec![0, 2, 2],
            vec![0, 2],
            vec![(1u64 << 53) + 1, u64::MAX],
        )
        .map_err(numeric_error)?;
        let mut encoded = Vec::new();
        write_frame(&mut encoded, matrix.view(), u64::to_le_bytes)?;
        let (r, c, offsets, indices, values) = read_counts_frame(&mut encoded.as_slice(), 3, 2)?;
        assert_eq!((r, c), (3, 2));
        assert_eq!(offsets, [0, 2, 2]);
        assert_eq!(indices, [0, 2]);
        assert_eq!(values, [(1u64 << 53) + 1, u64::MAX]);
        assert!(read_counts_frame(&mut encoded.as_slice(), 2, 2).is_err());
        assert!(read_counts_frame(&mut encoded.as_slice(), 3, 1).is_err());
        assert!(read_counts_frame(&mut &encoded[..encoded.len() - 1], 3, 2).is_err());
        encoded.push(0);
        assert!(read_counts_frame(&mut encoded.as_slice(), 3, 2).is_err());
        Ok(())
    }
}
