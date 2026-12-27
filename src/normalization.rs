//! Sparse TF-IDF and uncentered latent semantic indexing.

use kira_matrix::{TfidfModel, TfidfProfile};
use std::collections::HashMap;
use std::fmt;
use std::fs::File;
use std::io::{BufRead, BufWriter, Read, Write};
use std::path::Path;
use std::str::FromStr;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::fragment::buffered_input;
use crate::matrix::{
    AccessibilityMatrix, CountingStrategy, Csc, Feature, numeric_error, read_bed_ids,
    validate_labels, write_mex_bundle,
};
use crate::provenance::Deduplication;
use crate::{Error, Result};

#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TfidfMethod {
    Native,
    Signac1,
    Signac2,
    Signac3,
    Signac4,
}

impl FromStr for TfidfMethod {
    type Err = Error;

    fn from_str(value: &str) -> Result<Self> {
        match value {
            "kira" | "native" => Ok(Self::Native),
            "signac-1" => Ok(Self::Signac1),
            "signac-2" => Ok(Self::Signac2),
            "signac-3" => Ok(Self::Signac3),
            "signac-4" => Ok(Self::Signac4),
            _ => Err(Error::Invalid(format!("unknown TF-IDF method: {value}"))),
        }
    }
}

impl fmt::Display for TfidfMethod {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Native => "kira",
            Self::Signac1 => "signac-1",
            Self::Signac2 => "signac-2",
            Self::Signac3 => "signac-3",
            Self::Signac4 => "signac-4",
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct TfidfOptions {
    pub method: TfidfMethod,
    pub scale: f64,
}

impl Default for TfidfOptions {
    fn default() -> Self {
        Self {
            method: TfidfMethod::Native,
            scale: 10_000.0,
        }
    }
}

/// Assay properties that must agree when applying trained weights.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct NormalizationContext {
    counting: CountingStrategy,
    coordinate_state: String,
    weight_by_support: bool,
    deduplication: Deduplication,
    reference: Option<String>,
    sizes_sha256: Option<String>,
    sequence_sha256: Option<String>,
    pseudobulk: bool,
}

impl NormalizationContext {
    /// Keep the original KMP v1 tuple on disk while sharing assay validation.
    pub(crate) fn projection_release(&self) -> Result<String> {
        serde_json::to_string(&(
            "atac-v1",
            self.counting,
            self.weight_by_support,
            &self.coordinate_state,
            self.deduplication,
            &self.sizes_sha256,
            &self.sequence_sha256,
        ))
        .map_err(numeric_error)
    }

    pub(crate) fn from_counts(matrix: &AccessibilityMatrix) -> Option<Self> {
        matrix.provenance().map(|p| Self {
            counting: p.counting,
            coordinate_state: p.coordinate_state.clone(),
            weight_by_support: p.weight_by_support,
            deduplication: p.deduplication,
            reference: p.reference.clone(),
            sizes_sha256: p.sizes_sha256.clone(),
            sequence_sha256: p.sequence_sha256.clone(),
            pseudobulk: p.pseudobulk,
        })
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct TfidfLineage {
    context: Option<NormalizationContext>,
    fitted_counts_sha256: String,
    transformed_counts_sha256: String,
    normalized_sha256: Option<String>,
}

fn matrix_digest<T: kira_matrix::Value>(
    kind: &[u8],
    features: &[Feature],
    barcodes: &[String],
    matrix: kira_matrix::SparseView<'_, T>,
    little_endian: impl Fn(T) -> [u8; 8],
) -> String {
    let mut digest = Sha256::new();
    digest.update(kind);
    digest.update(matrix.shape().rows.to_le_bytes());
    digest.update(matrix.shape().cols.to_le_bytes());
    digest.update((matrix.data().len() as u64).to_le_bytes());
    for f in features {
        digest.update((f.id.len() as u64).to_le_bytes());
        digest.update(f.id.as_bytes());
        digest.update((f.contig.len() as u64).to_le_bytes());
        digest.update(f.contig.as_bytes());
        digest.update(f.start.to_le_bytes());
        digest.update(f.end.to_le_bytes());
    }
    for b in barcodes {
        digest.update((b.len() as u64).to_le_bytes());
        digest.update(b.as_bytes());
    }
    for &offset in matrix.indptr() {
        digest.update(offset.to_le_bytes());
    }
    for &row in matrix.indices() {
        digest.update(row.to_le_bytes());
    }
    for &value in matrix.data() {
        digest.update(little_endian(value));
    }
    crate::reference::finish(digest)
}

pub(crate) fn counts_digest(matrix: &AccessibilityMatrix) -> String {
    matrix_digest(
        b"kira-atac/counts/1",
        matrix.features(),
        matrix.barcodes(),
        matrix.view(),
        u64::to_le_bytes,
    )
}

fn normalized_digest(matrix: &NormalizedMatrix) -> String {
    matrix_digest(
        b"kira-atac/normalized/1",
        matrix.features(),
        matrix.barcodes(),
        matrix.view(),
        f64::to_le_bytes,
    )
}

pub(crate) fn file_digest(path: &Path) -> Result<String> {
    let mut reader = File::open(path)?;
    let mut digest = Sha256::new();
    let mut buffer = [0u8; 16 * 1024];
    loop {
        let n = reader.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        digest.update(&buffer[..n]);
    }
    Ok(crate::reference::finish(digest))
}

#[derive(Clone, Debug)]
pub struct TfidfParameters {
    pub options: TfidfOptions,
    features: Vec<Feature>,
    idf: Vec<Option<f64>>,
    lineage: Option<TfidfLineage>,
}

impl TfidfParameters {
    pub fn features(&self) -> &[Feature] {
        &self.features
    }

    /// A missing multiplier indicates an unseen row under a Signac profile.
    pub fn idf(&self) -> &[Option<f64>] {
        &self.idf
    }

    pub fn write(&self, mut writer: impl Write) -> Result<()> {
        writeln!(
            writer,
            "#tfidf\t{}\t{}",
            self.options.method, self.options.scale
        )?;
        if let Some(lineage) = &self.lineage {
            write!(writer, "#lineage-v1\t")?;
            serde_json::to_writer(&mut writer, lineage).map_err(numeric_error)?;
            writeln!(writer)?;
        }
        writeln!(writer, "id\tcontig\tstart\tend\tidf")?;
        for (feature, idf) in self.features.iter().zip(&self.idf) {
            let value = idf.map_or_else(|| "NA".to_owned(), |value| value.to_string());
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{value}",
                feature.id, feature.contig, feature.start, feature.end
            )?;
        }
        writer.flush()?;
        Ok(())
    }

    pub fn read(reader: impl BufRead) -> Result<Self> {
        let mut lines = reader.lines();
        let invalid = || Error::Invalid("invalid TF-IDF parameter table".into());
        let definition = lines.next().transpose()?.ok_or_else(invalid)?;
        let mut fields = definition.split('\t');
        let (Some("#tfidf"), Some(method), Some(scale), None) =
            (fields.next(), fields.next(), fields.next(), fields.next())
        else {
            return Err(invalid());
        };
        let options = TfidfOptions {
            method: method.parse()?,
            scale: scale.parse().map_err(|_| invalid())?,
        };
        check_tfidf_options(&options)?;
        let mut header = lines.next().transpose()?.ok_or_else(invalid)?;
        let lineage = if let Some(json) = header.strip_prefix("#lineage-v1\t") {
            let lineage = serde_json::from_str(json).map_err(numeric_error)?;
            header = lines.next().transpose()?.ok_or_else(invalid)?;
            Some(lineage)
        } else {
            None
        };
        if header != "id\tcontig\tstart\tend\tidf" {
            return Err(invalid());
        }
        let mut features = Vec::new();
        let mut idf = Vec::new();
        for line in lines {
            let line = line?;
            let mut fields = line.split('\t');
            let (Some(id), Some(contig), Some(start), Some(end), Some(value), None) = (
                fields.next(),
                fields.next(),
                fields.next(),
                fields.next(),
                fields.next(),
                fields.next(),
            ) else {
                return Err(invalid());
            };
            features.push(Feature {
                id: id.to_owned(),
                contig: contig.to_owned(),
                start: start.parse().map_err(|_| invalid())?,
                end: end.parse().map_err(|_| invalid())?,
            });
            idf.push(match value {
                "NA" if options.method != TfidfMethod::Native => None,
                value => Some(
                    value
                        .parse::<f64>()
                        .ok()
                        .filter(|v| v.is_finite() && *v > 0.0)
                        .ok_or_else(invalid)?,
                ),
            });
        }
        validate_labels(&features, &[])?;
        Ok(Self {
            options,
            features,
            idf,
            lineage,
        })
    }
}

#[derive(Debug)]
pub struct NormalizedMatrix {
    features: Vec<Feature>,
    barcodes: Vec<String>,
    data: Csc<f64>,
    parameters: Option<TfidfParameters>,
    provenance: Option<crate::provenance::Provenance>,
}

impl NormalizedMatrix {
    pub fn view(&self) -> kira_matrix::SparseView<'_, f64> {
        self.data.view()
    }
    pub fn features(&self) -> &[Feature] {
        &self.features
    }

    pub fn barcodes(&self) -> &[String] {
        &self.barcodes
    }

    pub fn column_offsets(&self) -> &[usize] {
        self.data.offsets()
    }

    pub fn row_indices(&self) -> &[usize] {
        self.data.rows()
    }

    pub fn values(&self) -> &[f64] {
        self.view().data()
    }

    pub fn parameters(&self) -> Option<&TfidfParameters> {
        self.parameters.as_ref()
    }

    pub fn write_matrix_market(&self, mut writer: impl Write) -> Result<()> {
        writeln!(writer, "%%MatrixMarket matrix coordinate real general")?;
        writeln!(
            writer,
            "{} {} {}",
            self.features.len(),
            self.barcodes.len(),
            self.values().len()
        )?;
        for (cell, offsets) in self.view().indptr().windows(2).enumerate() {
            for entry in offsets[0] as usize..offsets[1] as usize {
                writeln!(
                    writer,
                    "{} {} {:e}",
                    u64::from(self.view().indices()[entry]) + 1,
                    cell + 1,
                    self.values()[entry]
                )?;
            }
        }
        writer.flush()?;
        Ok(())
    }

    /// Write real-valued Market Exchange data with the original feature and
    /// barcode identities. Includes the TF-IDF parameter table when available.
    pub fn write_mex(&self, dir: &Path) -> Result<()> {
        write_mex_bundle(
            &self.features,
            &self.barcodes,
            dir,
            |writer| self.write_matrix_market(writer),
            |path| {
                if let Some(parameters) = &self.parameters {
                    parameters.write(BufWriter::new(File::create(
                        path.join("tfidf_parameters.tsv"),
                    )?))?;
                }
                crate::provenance::write(
                    path,
                    &self.features,
                    &self.barcodes,
                    "normalized",
                    self.provenance.as_ref(),
                )
            },
        )
    }
}

impl From<TfidfMethod> for TfidfProfile {
    fn from(method: TfidfMethod) -> Self {
        match method {
            TfidfMethod::Native => Self::KiraNative,
            TfidfMethod::Signac1 => Self::Signac1,
            TfidfMethod::Signac2 => Self::Signac2,
            TfidfMethod::Signac3 => Self::Signac3,
            TfidfMethod::Signac4 => Self::Signac4,
        }
    }
}

fn check_tfidf_options(options: &TfidfOptions) -> Result<()> {
    if !options.scale.is_finite() || options.scale <= 0.0 {
        return Err(Error::Invalid(
            "TF-IDF scale must be finite and positive".into(),
        ));
    }
    Ok(())
}

/// Normalize stored counts without densifying. The native IDF is
/// 1 + ln((1 + cell_count) / (1 + accessible_cells)). Signac profiles use
/// the feature count sum instead of the number of accessible cells, following
/// Signac 1.17.1's RunTFIDF.default.
pub fn tfidf(matrix: &AccessibilityMatrix, options: &TfidfOptions) -> Result<NormalizedMatrix> {
    check_tfidf_options(options)?;
    // A features-by-cells CSC is already the CSR of its transpose.
    let model = TfidfModel::fit_positional(
        matrix.view().transpose(),
        options.scale,
        options.method.into(),
    )
    .map_err(numeric_error)?;
    let idf = model
        .idf()
        .iter()
        .map(|&weight| (weight > 0.).then_some(weight))
        .collect();
    let parameters = TfidfParameters {
        options: *options,
        features: matrix.features().to_vec(),
        idf,
        lineage: Some(TfidfLineage {
            context: NormalizationContext::from_counts(matrix),
            fitted_counts_sha256: String::new(),
            transformed_counts_sha256: String::new(),
            normalized_sha256: None,
        }),
    };
    apply_tfidf(matrix, parameters)
}

/// Project onto fitted feature weights. Align rows by ID and verify the
/// corresponding coordinates, including when the incoming row order differs.
pub fn tfidf_with_parameters(
    matrix: &AccessibilityMatrix,
    parameters: &TfidfParameters,
) -> Result<NormalizedMatrix> {
    let Some(lineage) = &parameters.lineage else {
        return Err(Error::Invalid(
            "TF-IDF parameters lack assay context. Refit weights from reference counts.".into(),
        ));
    };
    if lineage.context != NormalizationContext::from_counts(matrix) {
        return Err(Error::Invalid(
            "TF-IDF parameters and counts have incompatible assay provenance".into(),
        ));
    }
    let by_id: HashMap<_, _> = parameters
        .features
        .iter()
        .enumerate()
        .map(|(row, feature)| (feature.id.as_str(), row))
        .collect();
    if by_id.len() != matrix.features().len() {
        return Err(Error::Invalid(
            "TF-IDF parameter and input feature sets differ".into(),
        ));
    }
    let mut aligned = Vec::with_capacity(matrix.features().len());
    for feature in matrix.features() {
        let row = by_id.get(feature.id.as_str()).ok_or_else(|| {
            Error::Invalid(format!("TF-IDF parameters lack feature {}", feature.id))
        })?;
        if parameters.features[*row] != *feature {
            return Err(Error::Invalid(format!(
                "TF-IDF coordinate mismatch for {}",
                feature.id
            )));
        }
        aligned.push(parameters.idf[*row]);
    }
    apply_tfidf(
        matrix,
        TfidfParameters {
            options: parameters.options,
            features: matrix.features().to_vec(),
            idf: aligned,
            lineage: Some(lineage.clone()),
        },
    )
}

fn apply_tfidf(
    matrix: &AccessibilityMatrix,
    mut parameters: TfidfParameters,
) -> Result<NormalizedMatrix> {
    for &row in matrix.view().indices() {
        if parameters.idf[row as usize].is_none() {
            return Err(Error::Invalid(format!(
                "cannot project counts for unseen Signac feature {}",
                matrix.features()[row as usize].id
            )));
        }
    }
    let model = TfidfModel::from_positional_idf(
        parameters.idf.iter().map(|x| x.unwrap_or(0.)).collect(),
        parameters.options.scale,
        parameters.options.method.into(),
    )
    .map_err(numeric_error)?;
    let (offsets, rows, values) = model
        .transform(matrix.view().transpose())
        .map_err(numeric_error)?
        .into_parts();
    let rows = rows
        .into_iter()
        .map(|i| u32::try_from(i).map_err(numeric_error))
        .collect::<Result<_>>()?;
    let normalized = Csc::new(
        matrix.features().len(),
        matrix.barcodes().len(),
        offsets,
        rows,
        values,
    )?;
    if let Some(lineage) = &mut parameters.lineage {
        lineage.transformed_counts_sha256 = counts_digest(matrix);
        if lineage.fitted_counts_sha256.is_empty() {
            lineage.fitted_counts_sha256 = lineage.transformed_counts_sha256.clone();
        }
        lineage.normalized_sha256 = Some(matrix_digest(
            b"kira-atac/normalized/1",
            matrix.features(),
            matrix.barcodes(),
            normalized.view(),
            f64::to_le_bytes,
        ));
    }
    Ok(NormalizedMatrix {
        features: matrix.features().to_vec(),
        barcodes: matrix.barcodes().to_vec(),
        data: normalized,
        parameters: Some(parameters),
        provenance: matrix.provenance().cloned(),
    })
}

struct MexData<T> {
    features: Vec<Feature>,
    barcodes: Vec<String>,
    offsets: Vec<u64>,
    rows: Vec<u32>,
    values: Vec<T>,
}

fn read_mex_values<T: kira_scio::Scalar>(
    dir: &Path,
    field: &str,
    limits: kira_scio::ReadLimits,
) -> Result<MexData<T>> {
    let path = dir.join("matrix.mtx.gz");
    let expected = format!("%%MatrixMarket matrix coordinate {field} general");
    if buffered_input(File::open(&path)?)?
        .lines()
        .next()
        .transpose()?
        .as_deref()
        != Some(&expected)
    {
        return Err(Error::Invalid(format!(
            "expected Matrix Market coordinate {field} general"
        )));
    }
    let input = kira_scio::Reader::new(path)
        .with_limits(limits)
        .with_ensembl_stripping(false)
        .require_feature_types(true)
        .with_qc(kira_scio::QcOptions::sums_only())
        .read_typed::<T>()
        .map_err(numeric_error)?;
    let meta = input.metadata;
    if !meta.report.is_clean()
        || !meta
            .feature_types
            .as_ref()
            .is_some_and(|types| types.len() == meta.n_genes && types.iter().all(|t| t == "Peaks"))
    {
        return Err(Error::Invalid(
            "expected a canonical Peaks MEX without repairs".into(),
        ));
    }
    let features = read_bed_ids(
        buffered_input(File::open(dir.join("peaks.bed"))?)?,
        Some(&meta.gene_ids),
    )?;
    if features.len() != meta.n_genes || meta.gene_ids.len() != meta.n_genes {
        return Err(Error::Invalid("MEX and BED dimensions differ".into()));
    }
    let (offsets, rows, values) = input.matrix.into_parts();
    if values.iter().any(|&v| !v.is_finite() || v <= T::default()) {
        return Err(Error::Invalid(
            "expected finite positive MEX entries".into(),
        ));
    }
    Ok(MexData {
        features,
        barcodes: meta.barcodes,
        offsets,
        rows,
        values,
    })
}

/// Read a peak MEX bundle with integer Matrix Market, feature IDs and BED.
pub fn read_mex(dir: &Path) -> Result<AccessibilityMatrix> {
    read_mex_limited(dir, Default::default())
}

pub fn read_mex_limited(dir: &Path, limits: kira_scio::ReadLimits) -> Result<AccessibilityMatrix> {
    let data = read_mex_values::<u64>(dir, "integer", limits)?;
    let mut matrix = AccessibilityMatrix::from_compact(
        data.features,
        data.barcodes,
        data.offsets,
        data.rows,
        data.values,
    )?;
    matrix.provenance =
        crate::provenance::read(dir, matrix.features(), matrix.barcodes(), "raw_counts")?;
    Ok(matrix)
}

/// Read a real-valued normalized MEX bundle. Its parameter table is optional.
pub fn read_normalized_mex(dir: &Path) -> Result<NormalizedMatrix> {
    read_normalized_mex_limited(dir, Default::default())
}

pub fn read_normalized_mex_limited(
    dir: &Path,
    limits: kira_scio::ReadLimits,
) -> Result<NormalizedMatrix> {
    let data = read_mex_values::<f64>(dir, "real", limits)?;
    validate_labels(&data.features, &data.barcodes)?;
    let parameters = match File::open(dir.join("tfidf_parameters.tsv")) {
        Ok(file) => {
            let parameters = TfidfParameters::read(buffered_input(file)?)?;
            if parameters.features != data.features {
                return Err(Error::Invalid(
                    "normalized MEX and parameter feature identities differ".into(),
                ));
            }
            Some(parameters)
        }
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => None,
        Err(error) => return Err(error.into()),
    };
    let matrix = NormalizedMatrix {
        provenance: crate::provenance::read(dir, &data.features, &data.barcodes, "normalized")?,
        data: Csc::new(
            data.features.len(),
            data.barcodes.len(),
            data.offsets,
            data.rows,
            data.values,
        )?,
        features: data.features,
        barcodes: data.barcodes,
        parameters,
    };
    if let Some(lineage) = matrix.parameters.as_ref().and_then(|p| p.lineage.as_ref())
        && lineage.normalized_sha256.as_deref() != Some(normalized_digest(&matrix).as_str())
    {
        return Err(Error::Invalid(
            "TF-IDF values disagree with their recorded provenance".into(),
        ));
    }
    Ok(matrix)
}

#[derive(Clone, Copy, Debug)]
pub struct LsiOptions {
    pub components: usize,
    pub seed: u64,
    pub max_iterations: usize,
    pub tolerance: f64,
    pub oversampling: usize,
    /// Budget for numerical workspace and output vectors in bytes.
    pub memory_limit: usize,
    pub allow_unconverged: bool,
}

impl Default for LsiOptions {
    fn default() -> Self {
        Self {
            components: 30,
            seed: 0,
            allow_unconverged: false,
            max_iterations: 100,
            tolerance: 1.0e-8,
            oversampling: 8,
            memory_limit: 1 << 30,
        }
    }
}

#[derive(Debug)]
pub struct LsiResult {
    pub iterations: usize,
    pub orthogonality_error: f64,
    pub seed: u64,
    pub tolerance: f64,
    pub depth_correlations: Vec<Option<f64>>,
    pub converged: bool,
    pub max_relative_residual: f64,
    pub singular_values: Vec<f64>,
    pub relative_residuals: Vec<f64>,
    barcodes: Vec<String>,
    feature_ids: Vec<String>,
    embeddings: Vec<Vec<f64>>,
    loadings: Vec<Vec<f64>>,
    source: LsiSource,
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct LsiSource {
    counts_sha256: Option<String>,
    normalized_sha256: Option<String>,
    fitted_tfidf: Option<TfidfOptions>,
    context: Option<NormalizationContext>,
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct LsiManifest {
    version: u32,
    source: LsiSource,
    embeddings_sha256: String,
    loadings_sha256: String,
}

impl NormalizedMatrix {
    pub(crate) fn verify_counts(&self, counts: &AccessibilityMatrix, digest: &str) -> Result<()> {
        let linked = self.parameters.as_ref().and_then(|p| p.lineage.as_ref());
        if !linked.is_some_and(|l| {
            l.transformed_counts_sha256 == digest
                && l.context == NormalizationContext::from_counts(counts)
        }) {
            return Err(Error::Invalid(
                "TF-IDF layer lacks provenance for these exact raw counts".into(),
            ));
        }
        Ok(())
    }
}

pub(crate) fn verify_lsi(
    dir: &Path,
    manifest: &Path,
    counts: &AccessibilityMatrix,
    digest: &str,
    normalized: Option<&NormalizedMatrix>,
) -> Result<()> {
    let m: LsiManifest = serde_json::from_reader(File::open(manifest)?).map_err(numeric_error)?;
    if m.version != 1
        || m.source.counts_sha256.as_deref() != Some(digest)
        || m.source.context != NormalizationContext::from_counts(counts)
        || m.embeddings_sha256 != file_digest(&dir.join("embeddings.tsv"))?
        || m.loadings_sha256 != file_digest(&dir.join("loadings.tsv"))?
    {
        return Err(Error::Invalid(
            "LSI files disagree with their recorded input or output provenance".into(),
        ));
    }
    if let Some(matrix) = normalized {
        let matches = if let Some(ref expected) = m.source.normalized_sha256 {
            expected == &normalized_digest(matrix)
        } else {
            matrix.parameters.as_ref().is_some_and(|p| {
                Some(p.options) == m.source.fitted_tfidf
                    && p.lineage
                        .as_ref()
                        .is_some_and(|l| l.fitted_counts_sha256 == digest)
            })
        };
        if !matches {
            return Err(Error::Invalid(
                "LSI and the exported TF-IDF layer use different normalization".into(),
            ));
        }
    }
    Ok(())
}

impl LsiResult {
    /// Bind the completed embedding and loading tables to their matrix input.
    pub fn write_manifest(&self, dir: &Path) -> Result<()> {
        let manifest = LsiManifest {
            version: 1,
            source: LsiSource {
                counts_sha256: self.source.counts_sha256.clone(),
                normalized_sha256: self.source.normalized_sha256.clone(),
                fitted_tfidf: self.source.fitted_tfidf,
                context: self.source.context.clone(),
            },
            embeddings_sha256: file_digest(&dir.join("embeddings.tsv"))?,
            loadings_sha256: file_digest(&dir.join("loadings.tsv"))?,
        };
        let mut writer = BufWriter::new(File::create(dir.join("lsi_metadata.json"))?);
        serde_json::to_writer_pretty(&mut writer, &manifest).map_err(numeric_error)?;
        writeln!(writer)?;
        writer.flush()?;
        Ok(())
    }
    /// Component-major cell embeddings (right singular vectors times singular values).
    pub fn embeddings(&self) -> &[Vec<f64>] {
        &self.embeddings
    }

    /// Component-major feature loadings (left singular vectors).
    pub fn loadings(&self) -> &[Vec<f64>] {
        &self.loadings
    }

    pub fn write_embeddings(&self, writer: impl Write) -> Result<()> {
        write_lsi_vectors(writer, "barcode", &self.barcodes, &self.embeddings)
    }

    pub fn write_loadings(&self, writer: impl Write) -> Result<()> {
        write_lsi_vectors(writer, "feature_id", &self.feature_ids, &self.loadings)
    }

    pub fn write_singular_values(&self, mut writer: impl Write) -> Result<()> {
        writeln!(writer, "component\tsingular_value\trelative_residual")?;
        for (i, (value, residual)) in self
            .singular_values
            .iter()
            .zip(&self.relative_residuals)
            .enumerate()
        {
            writeln!(writer, "{}\t{value:e}\t{residual:e}", i + 1)?;
        }
        writer.flush()?;
        Ok(())
    }

    pub fn write_diagnostics(&self, mut writer: impl Write) -> Result<()> {
        writeln!(
            writer,
            "iterations\tconverged\tmax_relative_residual\torthogonality_error\tseed\ttolerance"
        )?;
        writeln!(
            writer,
            "{}\t{}\t{:e}\t{:e}\t{}\t{:e}",
            self.iterations,
            self.converged,
            self.max_relative_residual,
            self.orthogonality_error,
            self.seed,
            self.tolerance
        )?;
        writer.flush()?;
        Ok(())
    }
}

fn write_lsi_vectors(
    mut writer: impl Write,
    label: &str,
    names: &[String],
    vectors: &[Vec<f64>],
) -> Result<()> {
    write!(writer, "{label}")?;
    for component in 1..=vectors.len() {
        write!(writer, "\tLSI{component}")?;
    }
    writeln!(writer)?;
    for (row, name) in names.iter().enumerate() {
        write!(writer, "{name}")?;
        for vector in vectors {
            write!(writer, "\t{:e}", vector[row])?;
        }
        writeln!(writer)?;
    }
    writer.flush()?;
    Ok(())
}

pub(crate) fn solver(options: &LsiOptions) -> Result<kira_matrix::SvdOptions> {
    crate::resources::check_rss()?;
    let powers = options
        .max_iterations
        .checked_sub(1)
        .ok_or_else(|| Error::Invalid("LSI requires a positive iteration budget".into()))?;
    if !(0.0..1.0).contains(&options.tolerance) || options.tolerance == 0.0 {
        return Err(Error::Invalid(
            "LSI tolerance must be between zero and one".into(),
        ));
    }
    Ok(kira_matrix::SvdOptions {
        rank: options.components,
        seed: options.seed,
        oversampling: options.oversampling,
        tolerance: options.tolerance,
        memory_bytes: options.memory_limit,
        power_iterations: 0,
        max_power_iterations: Some(powers),
        allow_unconverged: options.allow_unconverged,
        ..Default::default()
    })
}

fn correlation(x: &[f64], y: &[f64]) -> Option<f64> {
    let mx = x.iter().sum::<f64>() / x.len() as f64;
    let my = y.iter().sum::<f64>() / y.len() as f64;
    let (mut xy, mut xx, mut yy) = (0., 0., 0.);
    for (&a, &b) in x.iter().zip(y) {
        xy += (a - mx) * (b - my);
        xx += (a - mx).powi(2);
        yy += (b - my).powi(2);
    }
    (xx > 0. && yy > 0.).then(|| (xy / (xx * yy).sqrt()).clamp(-1., 1.))
}

// Consume one side at a time so the two full transposes never coexist with
// both solver buffers. A single component already has the required layout.
fn component_vectors(values: Vec<f64>, k: usize) -> Vec<Vec<f64>> {
    if k == 1 {
        return vec![values];
    }
    (0..k)
        .map(|i| values.chunks_exact(k).map(|row| row[i]).collect())
        .collect()
}

fn factor_bytes(left: usize, right: usize, k: usize, depth: usize) -> Result<usize> {
    let left = left as u128;
    let right = right as u128;
    let depth = depth as u128;
    let peak = if k == 1 {
        left + right + depth
    } else {
        (left + 2 * right).max(2 * left + right + depth)
    };
    usize::try_from((peak + 3 * k as u128) * size_of::<f64>() as u128)
        .map_err(|_| Error::Invalid("LSI factor workspace size overflow".into()))
}

fn factors(
    svd: kira_matrix::TruncatedSvd,
    features: &[Feature],
    barcodes: &[String],
    options: &LsiOptions,
    counts: Option<&AccessibilityMatrix>,
    source: LsiSource,
) -> Result<LsiResult> {
    crate::resources::check_rss()?;
    let k = options.components;
    let floor = svd.singular_values[0] * f64::EPSILON * features.len().max(barcodes.len()) as f64;
    if svd
        .singular_values
        .iter()
        .any(|&v| !v.is_finite() || v <= floor)
    {
        return Err(Error::Invalid(
            "requested LSI components exceed numerical rank".into(),
        ));
    }
    let bytes = factor_bytes(
        svd.left.len(),
        svd.right.len(),
        k,
        if counts.is_some() { barcodes.len() } else { 0 },
    )?;
    if bytes > options.memory_limit {
        return Err(Error::Invalid(
            "LSI factor conversion exceeds memory limit".into(),
        ));
    }
    let mut loadings = component_vectors(svd.right, k);
    let mut embeddings = component_vectors(svd.left, k);
    let mut depth_correlations = Vec::new();
    let depth = counts.map(|matrix| {
        matrix
            .view()
            .indptr()
            .windows(2)
            .map(|pair| {
                matrix.values()[pair[0] as usize..pair[1] as usize]
                    .iter()
                    .map(|&v| v as f64)
                    .sum::<f64>()
            })
            .collect::<Vec<_>>()
    });
    for (i, &sigma) in svd.singular_values.iter().enumerate() {
        let loading = &mut loadings[i];
        // Resolve the sign ambiguity with the largest absolute loading.
        let sign = loading
            .iter()
            .max_by(|a, b| a.abs().total_cmp(&b.abs()))
            .unwrap()
            .signum();
        for v in loading {
            *v *= sign;
        }
        let embedding = &mut embeddings[i];
        for v in embedding.iter_mut() {
            *v = *v * sigma * sign;
        }
        if let Some(depth) = &depth {
            depth_correlations.push(correlation(embedding, depth));
        }
    }
    Ok(LsiResult {
        iterations: svd.power_iterations + 1,
        converged: svd.converged,
        max_relative_residual: svd.relative_residuals.iter().copied().fold(0., f64::max),
        orthogonality_error: svd.orthogonality_error,
        seed: options.seed,
        tolerance: options.tolerance,
        singular_values: svd.singular_values,
        relative_residuals: svd.relative_residuals,
        barcodes: barcodes.to_vec(),
        feature_ids: features.iter().map(|f| f.id.clone()).collect(),
        embeddings,
        loadings,
        source,
        depth_correlations,
    })
}

/// Decompose a previously normalized feature-by-cell matrix without centering.
pub fn lsi(matrix: &NormalizedMatrix, options: &LsiOptions) -> Result<LsiResult> {
    let svd = kira_matrix::truncated_svd(&matrix.view().transpose(), solver(options)?)
        .map_err(numeric_error)?;
    let lineage = matrix.parameters.as_ref().and_then(|p| p.lineage.as_ref());
    let source = LsiSource {
        counts_sha256: lineage.map(|l| l.transformed_counts_sha256.clone()),
        normalized_sha256: Some(normalized_digest(matrix)),
        fitted_tfidf: None,
        context: lineage.and_then(|l| l.context.clone()),
    };
    factors(
        svd,
        matrix.features(),
        matrix.barcodes(),
        options,
        None,
        source,
    )
}

/// Fit TF-IDF and apply it lazily during the factorization.
pub fn lsi_counts(
    matrix: &AccessibilityMatrix,
    normalization: &TfidfOptions,
    options: &LsiOptions,
) -> Result<LsiResult> {
    let svd = kira_matrix::lsi(
        matrix.view().transpose(),
        normalization.scale,
        normalization.method.into(),
        solver(options)?,
    )
    .map_err(numeric_error)?;
    factors(
        svd,
        matrix.features(),
        matrix.barcodes(),
        options,
        Some(matrix),
        LsiSource {
            counts_sha256: Some(counts_digest(matrix)),
            normalized_sha256: None,
            fitted_tfidf: Some(*normalization),
            context: NormalizationContext::from_counts(matrix),
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn example() -> Result<AccessibilityMatrix> {
        let features =
            crate::matrix::read_bed("chr1\t5\t7\tf0\nchr1\t7\t8\tf1\nchr2\t0\t2\tf2\n".as_bytes())?;
        // Column A: [1, 0, 0]. Column B: [3, 1, 0]. Column C: [0, 0, 0].
        AccessibilityMatrix::from_csc(
            features,
            vec!["A".into(), "B".into(), "C".into()],
            vec![0, 1, 3, 3],
            vec![0, 0, 1],
            vec![1, 3, 1],
        )
    }

    fn close(actual: f64, expected: f64, tolerance: f64) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "expected {expected}, obtained {actual}"
        );
    }

    #[test]
    fn normalize_matches_independent_formulas_for_weighted_rows_and_empty_columns() -> Result<()> {
        let matrix = example()?;
        let ln = f64::ln;
        let rarity0 = 1.0 + ln(4.0 / 3.0);
        let rarity1 = 1.0 + ln(2.0);
        let expected = [
            (
                TfidfMethod::Native,
                [10.0 * rarity0, 7.5 * rarity0, 2.5 * rarity1],
            ),
            (TfidfMethod::Signac1, [ln(8.5), ln(6.625), ln(8.5)]),
            (
                TfidfMethod::Signac2,
                [ln(1.75), 0.75 * ln(1.75), 0.25 * ln(4.0)],
            ),
            (
                TfidfMethod::Signac3,
                [ln(11.0) * ln(1.75), ln(8.5) * ln(1.75), ln(3.5) * ln(4.0)],
            ),
            (TfidfMethod::Signac4, [0.75, 2.25, 3.0]),
        ];
        for (method, expected) in expected {
            let normalized = tfidf(
                &matrix,
                &TfidfOptions {
                    method,
                    scale: 10.0,
                },
            )?;
            assert_eq!(normalized.column_offsets(), [0, 1, 3, 3]);
            assert_eq!(normalized.row_indices(), [0, 0, 1]);
            for (&value, expected) in normalized.values().iter().zip(expected) {
                close(value, expected, 1.0e-13);
            }
        }
        Ok(())
    }

    #[test]
    fn parameter_projection_checks_coordinates_and_aligns_permuted_rows() -> Result<()> {
        let matrix = example()?;
        let original = tfidf(&matrix, &TfidfOptions::default())?;
        let mut features = matrix.features().to_vec();
        features.swap(0, 1);
        let alternate = AccessibilityMatrix::from_csc(
            features.clone(),
            matrix.barcodes().to_vec(),
            vec![0, 1, 3, 3],
            vec![1, 0, 1],
            vec![1, 1, 3],
        )?;
        let mut serialized = Vec::new();
        original.parameters().unwrap().write(&mut serialized)?;
        let parameters = TfidfParameters::read(serialized.as_slice())?;
        let projected = tfidf_with_parameters(&alternate, &parameters)?;
        assert_eq!(
            projected.values(),
            [
                original.values()[0],
                original.values()[2],
                original.values()[1]
            ]
        );

        features[0].end += 1;
        let different = AccessibilityMatrix::from_csc(
            features,
            matrix.barcodes().to_vec(),
            vec![0, 1, 3, 3],
            vec![1, 0, 1],
            vec![1, 1, 3],
        )?;
        assert!(tfidf_with_parameters(&different, &parameters).is_err());
        Ok(())
    }

    #[test]
    fn raw_and_real_mex_preserve_matrix_kind_and_named_axes() -> Result<()> {
        let matrix = example()?;
        let normalized = tfidf(&matrix, &TfidfOptions::default())?;
        let temp = tempfile::tempdir()?;
        let raw_path = temp.path().join("raw");
        let normalized_path = temp.path().join("normalized");
        matrix.write_mex(&raw_path)?;
        normalized.write_mex(&normalized_path)?;
        assert_eq!(read_mex(&raw_path)?, matrix);
        assert!(read_normalized_mex(&raw_path).is_err());
        assert!(read_mex(&normalized_path).is_err());
        let reloaded = read_normalized_mex(&normalized_path)?;
        assert_eq!(reloaded.barcodes(), matrix.barcodes());
        assert_eq!(reloaded.features(), matrix.features());
        assert_eq!(reloaded.values(), normalized.values());
        assert_eq!(
            reloaded.parameters().unwrap().idf(),
            normalized.parameters().unwrap().idf()
        );
        Ok(())
    }

    #[test]
    fn typed_mex_preserves_large_counts_and_rejects_repairs() -> Result<()> {
        use flate2::{Compression, write::GzEncoder};
        let temp = tempfile::tempdir()?;
        let dir = temp.path().join("test");
        let matrix = AccessibilityMatrix::from_compact(
            crate::matrix::read_bed(&b"chr1\t0\t5\tp\n"[..])?,
            vec!["a".into()],
            vec![0, 1],
            vec![0],
            vec![(1 << 53) + 1],
        )?;
        matrix.write_mex(&dir)?;
        assert_eq!(read_mex(&dir)?.values(), &[(1 << 53) + 1]);
        std::fs::write(dir.join("peaks.bed"), "chr1\t0\t5\tother\n")?;
        assert!(read_mex(&dir).is_err());
        std::fs::write(dir.join("peaks.bed"), "chr1\t0\t5\tp\n")?;
        for kind in ["Gene Expression", "Peaks"] {
            let mut gz = GzEncoder::new(
                File::create(dir.join("features.tsv.gz"))?,
                Compression::default(),
            );
            writeln!(gz, "p\tp\t{kind}")?;
            gz.finish()?;
            assert_eq!(read_mex(&dir).is_ok(), kind == "Peaks");
        }
        for body in ["1 1 1\n1 1 0\n", "1 1 2\n1 1 1\n1 1 2\n"] {
            let mut gz = GzEncoder::new(
                File::create(dir.join("matrix.mtx.gz"))?,
                Compression::default(),
            );
            write!(
                gz,
                "%%MatrixMarket matrix coordinate integer general\n{body}"
            )?;
            gz.finish()?;
            assert!(read_mex(&dir).is_err());
        }
        Ok(())
    }

    #[test]
    fn signac_projection_rejects_previously_empty_features() -> Result<()> {
        let counts = example()?;
        let reference = tfidf(
            &counts,
            &TfidfOptions {
                method: TfidfMethod::Signac1,
                ..Default::default()
            },
        )?;
        assert_eq!(reference.parameters().unwrap().idf()[2], None);
        let query = AccessibilityMatrix::from_compact(
            counts.features().to_vec(),
            vec!["q".into()],
            vec![0, 1],
            vec![2],
            vec![1],
        )?;
        assert!(tfidf_with_parameters(&query, reference.parameters().unwrap()).is_err());
        Ok(())
    }

    #[test]
    fn lazy_lsi_matches_materialized_for_all_profiles() -> Result<()> {
        let counts = example()?;
        let options = LsiOptions {
            components: 2,
            ..Default::default()
        };
        for method in [
            TfidfMethod::Native,
            TfidfMethod::Signac1,
            TfidfMethod::Signac2,
            TfidfMethod::Signac3,
            TfidfMethod::Signac4,
        ] {
            let settings = TfidfOptions {
                method,
                ..Default::default()
            };
            let lazy = lsi_counts(&counts, &settings, &options)?;
            let explicit = lsi(&tfidf(&counts, &settings)?, &options)?;
            assert!(lazy.converged && lazy.orthogonality_error < options.tolerance);
            assert_eq!(lazy.depth_correlations.len(), 2);
            for (a, b) in lazy
                .embeddings()
                .iter()
                .flatten()
                .zip(explicit.embeddings().iter().flatten())
            {
                close(*a, *b, 1e-8);
            }
        }
        Ok(())
    }

    fn analytic_lsi_matrix() -> Result<NormalizedMatrix> {
        let integer = example()?;
        // [[3, 3, 0], [0, 0, 2], [0, 0, 1]] has singular values sqrt(18), sqrt(5), 0.
        // Its second right singular vector is [0, 0, 1].
        Ok(NormalizedMatrix {
            features: integer.features().to_vec(),
            barcodes: integer.barcodes().to_vec(),
            data: Csc::new(
                3,
                3,
                vec![0, 1, 2, 4],
                vec![0, 0, 1, 2],
                vec![3., 3., 2., 1.],
            )?,
            parameters: None,
            provenance: None,
        })
    }

    #[test]
    fn factor_conversion_reuses_rank_one_and_budgets_both_orientations() -> Result<()> {
        let flat = vec![2., 4., -6.];
        let ptr = flat.as_ptr();
        let columns = component_vectors(flat, 1);
        assert_eq!(columns[0].as_ptr(), ptr);
        assert_eq!(columns[0], [2., 4., -6.]);
        assert_eq!(
            component_vectors(vec![2., 3., 4., 5., -6., 7.], 2),
            [vec![2., 4., -6.], vec![3., 5., 7.]]
        );
        assert_eq!(factor_bytes(2, 8, 2, 1)?, 24 * 8);
        assert_eq!(factor_bytes(8, 2, 2, 4)?, 28 * 8);
        assert!(factor_bytes(usize::MAX, 1, 2, 0).is_err());
        Ok(())
    }

    #[test]
    fn lsi_matches_analytic_singular_values_loadings_and_embeddings() -> Result<()> {
        let matrix = analytic_lsi_matrix()?;
        let options = LsiOptions {
            components: 2,
            oversampling: 0,
            ..LsiOptions::default()
        };
        let result = lsi(&matrix, &options)?;
        assert!(result.converged);
        assert!(result.max_relative_residual < 1.0e-8);
        for (value, expected) in result
            .singular_values
            .iter()
            .zip([18_f64.sqrt(), 5_f64.sqrt()])
        {
            close(*value, expected, 1.0e-10);
        }
        for (column, expected) in result
            .embeddings()
            .iter()
            .zip([[3.0, 3.0, 0.0], [0.0, 0.0, 5_f64.sqrt()]])
        {
            for (&value, expected) in column.iter().zip(expected) {
                close(value, expected, 1.0e-8);
            }
        }
        close(result.loadings()[1][1], 2.0 / 5_f64.sqrt(), 1.0e-8);
        Ok(())
    }

    #[test]
    fn lsi_reports_iteration_budget_and_rejects_excess_rank_or_memory() -> Result<()> {
        let matrix = analytic_lsi_matrix()?;
        let early = LsiOptions {
            components: 1,
            oversampling: 0,
            max_iterations: 1,
            ..LsiOptions::default()
        };
        assert!(lsi(&matrix, &early).is_err());
        let result = lsi(
            &matrix,
            &LsiOptions {
                allow_unconverged: true,
                ..early
            },
        )?;
        assert!(!result.converged);
        assert_eq!(result.iterations, 1);
        assert!(result.max_relative_residual > early.tolerance);
        assert!(
            lsi(
                &matrix,
                &LsiOptions {
                    memory_limit: 1,
                    ..early
                }
            )
            .is_err()
        );
        assert!(
            lsi(
                &matrix,
                &LsiOptions {
                    components: 3,
                    ..early
                }
            )
            .is_err()
        );
        Ok(())
    }
}
