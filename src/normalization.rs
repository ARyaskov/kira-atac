//! Sparse TF-IDF and uncentered latent semantic indexing.

use std::collections::HashMap;
use std::fmt;
use std::fs::File;
use std::io::{BufRead, BufWriter, Write};
use std::path::Path;
use std::str::FromStr;

use crate::fragment::buffered_input;
use crate::matrix::{
    AccessibilityMatrix, Csc, Feature, numeric_error, read_bed_ids, validate_labels,
    write_mex_bundle,
};
use crate::{Error, Result};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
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

#[derive(Clone, Copy, Debug)]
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

#[derive(Clone, Debug)]
pub struct TfidfParameters {
    pub options: TfidfOptions,
    features: Vec<Feature>,
    idf: Vec<Option<f64>>,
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
        if lines.next().transpose()?.as_deref() != Some("id\tcontig\tstart\tend\tidf") {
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
        })
    }
}

#[derive(Debug)]
pub struct NormalizedMatrix {
    features: Vec<Feature>,
    barcodes: Vec<String>,
    data: Csc<f64>,
    parameters: Option<TfidfParameters>,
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
                Ok(())
            },
        )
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
    let mut row_totals = vec![0_u128; matrix.features().len()];
    for (&row, &count) in matrix.row_indices().iter().zip(matrix.values()) {
        let amount = if options.method == TfidfMethod::Native {
            1
        } else {
            u128::from(count)
        };
        row_totals[row] += amount;
    }
    let cells = matrix.barcodes().len() as f64;
    let idf = row_totals
        .into_iter()
        .map(|total| {
            if options.method == TfidfMethod::Native {
                return Some(1.0 + ((1.0 + cells) / (1.0 + total as f64)).ln());
            }
            if total == 0 {
                return None;
            }
            let weight = cells / total as f64;
            Some(match options.method {
                TfidfMethod::Signac2 | TfidfMethod::Signac3 => weight.ln_1p(),
                _ => weight,
            })
        })
        .collect();
    let parameters = TfidfParameters {
        options: *options,
        features: matrix.features().to_vec(),
        idf,
    };
    apply_tfidf(matrix, parameters)
}

/// Project onto fitted feature weights. Align rows by ID and verify the
/// corresponding coordinates, including when the incoming row order differs.
pub fn tfidf_with_parameters(
    matrix: &AccessibilityMatrix,
    parameters: &TfidfParameters,
) -> Result<NormalizedMatrix> {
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
        },
    )
}

fn apply_tfidf(
    matrix: &AccessibilityMatrix,
    parameters: TfidfParameters,
) -> Result<NormalizedMatrix> {
    let mut values = Vec::with_capacity(matrix.values().len());
    let mut rows = Vec::with_capacity(matrix.row_indices().len());
    let mut offsets = Vec::with_capacity(matrix.column_offsets().len());
    offsets.push(0);
    let TfidfOptions { method, scale } = parameters.options;
    for boundaries in matrix.column_offsets().windows(2) {
        let span = boundaries[0]..boundaries[1];
        let depth: u128 = matrix.values()[span.clone()]
            .iter()
            .map(|&count| u128::from(count))
            .sum();
        for (&row, &count) in matrix.row_indices()[span.clone()]
            .iter()
            .zip(&matrix.values()[span])
        {
            let weight = parameters.idf[row].ok_or_else(|| {
                Error::Invalid(format!(
                    "cannot project counts for unseen Signac feature {}",
                    matrix.features()[row].id
                ))
            })?;
            let tf = count as f64 / depth as f64;
            let value = match method {
                TfidfMethod::Native => tf * weight * scale,
                TfidfMethod::Signac1 => (tf * weight * scale).ln_1p(),
                TfidfMethod::Signac2 => tf * weight,
                TfidfMethod::Signac3 => (tf * scale).ln_1p() * weight,
                TfidfMethod::Signac4 => count as f64 * weight,
            };
            if !value.is_finite() {
                return Err(Error::Invalid(
                    "TF-IDF value exceeded floating-point range".into(),
                ));
            }
            if value > 0.0 {
                rows.push(row);
                values.push(value);
            }
        }
        offsets.push(values.len());
    }
    Ok(NormalizedMatrix {
        features: matrix.features().to_vec(),
        barcodes: matrix.barcodes().to_vec(),
        data: Csc::new(
            matrix.features().len(),
            matrix.barcodes().len(),
            offsets.into_iter().map(|x| x as u64).collect(),
            rows.into_iter().map(|x| x as u32).collect(),
            values,
        )?,
        parameters: Some(parameters),
    })
}

struct MexData<T> {
    features: Vec<Feature>,
    barcodes: Vec<String>,
    offsets: Vec<u64>,
    rows: Vec<u32>,
    values: Vec<T>,
}

fn read_mex_values<T: kira_scio::Scalar>(dir: &Path, field: &str) -> Result<MexData<T>> {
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
    let data = read_mex_values::<u64>(dir, "integer")?;
    AccessibilityMatrix::from_compact(
        data.features,
        data.barcodes,
        data.offsets,
        data.rows,
        data.values,
    )
}

/// Read a real-valued normalized MEX bundle. Its parameter table is optional.
pub fn read_normalized_mex(dir: &Path) -> Result<NormalizedMatrix> {
    let data = read_mex_values::<f64>(dir, "real")?;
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
    Ok(NormalizedMatrix {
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
    })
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
}

impl Default for LsiOptions {
    fn default() -> Self {
        Self {
            components: 30,
            seed: 42,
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
    pub converged: bool,
    pub max_relative_residual: f64,
    pub singular_values: Vec<f64>,
    pub relative_residuals: Vec<f64>,
    barcodes: Vec<String>,
    feature_ids: Vec<String>,
    embeddings: Vec<Vec<f64>>,
    loadings: Vec<Vec<f64>>,
}

impl LsiResult {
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
        writeln!(writer, "iterations\tconverged\tmax_relative_residual")?;
        writeln!(
            writer,
            "{}\t{}\t{:e}",
            self.iterations, self.converged, self.max_relative_residual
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

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(x, y)| x * y).sum()
}

fn norm(x: &[f64]) -> f64 {
    dot(x, x).sqrt()
}

fn axpy(y: &mut [f64], x: &[f64], weight: f64) {
    for (output, input) in y.iter_mut().zip(x) {
        *output += weight * input;
    }
}

/// Twice-reorthogonalized modified Gram-Schmidt. Compact away dependent columns.
fn orthonormalize(columns: Vec<Vec<f64>>) -> Vec<Vec<f64>> {
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(columns.len());
    for mut column in columns {
        let before = norm(&column);
        for _ in 0..2 {
            for direction in &basis {
                let projection = dot(&column, direction);
                axpy(&mut column, direction, -projection);
            }
        }
        let magnitude = norm(&column);
        if magnitude > 1.0e-12 * before && magnitude.is_finite() {
            for value in &mut column {
                *value /= magnitude;
            }
            basis.push(column);
        }
    }
    basis
}

/// SplitMix64 gives a fixed deterministic starting block without a runtime dependency.
fn random_coordinate(state: &mut u64) -> f64 {
    *state = state.wrapping_add(0x9e3779b97f4a7c15);
    let mut mixed = *state;
    mixed = (mixed ^ (mixed >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    mixed = (mixed ^ (mixed >> 27)).wrapping_mul(0x94d049bb133111eb);
    let bits = (mixed ^ (mixed >> 31)) >> 11;
    bits as f64 * (1.0 / (1_u64 << 52) as f64) - 1.0
}

struct SparseOperator<'a> {
    matrix: &'a NormalizedMatrix,
    scale: f64,
}

impl SparseOperator<'_> {
    fn multiply(&self, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.matrix.features.len()];
        for (column, boundaries) in self.matrix.column_offsets().windows(2).enumerate() {
            for entry in boundaries[0]..boundaries[1] {
                y[self.matrix.row_indices()[entry]] +=
                    x[column] * (self.matrix.values()[entry] / self.scale);
            }
        }
        y
    }

    fn transpose_multiply(&self, x: &[f64]) -> Vec<f64> {
        self.matrix
            .column_offsets()
            .windows(2)
            .map(|boundaries| {
                (boundaries[0]..boundaries[1])
                    .map(|entry| {
                        x[self.matrix.row_indices()[entry]]
                            * (self.matrix.values()[entry] / self.scale)
                    })
                    .sum()
            })
            .collect()
    }
}

/// Diagonalize only the small projected Gram matrix with cyclic Jacobi sweeps.
fn projected_vectors(columns: &[Vec<f64>]) -> Result<Vec<Vec<f64>>> {
    let size = columns.len();
    let mut gram = vec![vec![0.0; size]; size];
    for i in 0..size {
        for j in i..size {
            let value = dot(&columns[i], &columns[j]);
            gram[i][j] = value;
            gram[j][i] = value;
        }
    }
    let mut vectors = vec![vec![0.0; size]; size];
    for (i, vector) in vectors.iter_mut().enumerate() {
        vector[i] = 1.0;
    }
    let threshold = (0..size).map(|i| gram[i][i]).fold(0.0, f64::max) * (8.0 * f64::EPSILON);
    for _ in 0..64 {
        let mut rotated = false;
        for p in 0..size {
            for q in p + 1..size {
                let off = gram[p][q];
                if off.abs() <= threshold {
                    continue;
                }
                rotated = true;
                let tau = (gram[q][q] - gram[p][p]) / (2.0 * off);
                let tangent = tau.signum() / (tau.abs() + tau.hypot(1.0));
                let cosine = 1.0 / tangent.hypot(1.0);
                let sine = tangent * cosine;
                gram[p][p] -= tangent * off;
                gram[q][q] += tangent * off;
                gram[p][q] = 0.0;
                gram[q][p] = 0.0;
                for k in 0..size {
                    if k != p && k != q {
                        let left = cosine * gram[p][k] - sine * gram[q][k];
                        let right = sine * gram[p][k] + cosine * gram[q][k];
                        gram[p][k] = left;
                        gram[k][p] = left;
                        gram[q][k] = right;
                        gram[k][q] = right;
                    }
                    let left = cosine * vectors[p][k] - sine * vectors[q][k];
                    let right = sine * vectors[p][k] + cosine * vectors[q][k];
                    vectors[p][k] = left;
                    vectors[q][k] = right;
                }
            }
        }
        if !rotated {
            let mut ranked: Vec<_> = vectors.into_iter().enumerate().collect();
            ranked.sort_by(|(i, _), (j, _)| gram[*j][*j].total_cmp(&gram[*i][*i]));
            return Ok(ranked.into_iter().map(|(_, vector)| vector).collect());
        }
    }
    Err(Error::Invalid(
        "projected LSI eigensolver did not converge".into(),
    ))
}

fn combine(columns: &[Vec<f64>], weights: &[f64]) -> Vec<f64> {
    let mut combined = vec![0.0; columns[0].len()];
    for (column, &weight) in columns.iter().zip(weights) {
        axpy(&mut combined, column, weight);
    }
    combined
}

fn workspace_bytes(
    features: usize,
    cells: usize,
    block: usize,
    components: usize,
) -> Option<usize> {
    let dimension = features.checked_add(cells)?;
    let vector_units = block
        .checked_mul(2)?
        .checked_add(components.checked_mul(2)?)?;
    let projected = block.checked_mul(block)?.checked_mul(4)?;
    dimension
        .checked_mul(vector_units)?
        .checked_add(projected)?
        .checked_mul(size_of::<f64>())
}

/// Compute an uncentered truncated SVD with deterministic block subspace
/// iteration. Sparse multiplication alternates with reorthogonalization.
/// Only the small projected system is diagonalized as a dense matrix.
pub fn lsi(matrix: &NormalizedMatrix, options: &LsiOptions) -> Result<LsiResult> {
    let cells = matrix.barcodes.len();
    let features = matrix.features.len();
    let rank_bound = cells.min(features);
    let k = options.components;
    if k == 0
        || k > rank_bound
        || options.max_iterations == 0
        || !options.tolerance.is_finite()
        || !(0.0..1.0).contains(&options.tolerance)
        || options.tolerance == 0.0
    {
        return Err(Error::Invalid(
            "invalid LSI component count, iteration limit or tolerance".into(),
        ));
    }
    let block = k.saturating_add(options.oversampling).min(rank_bound);
    if workspace_bytes(features, cells, block, k).is_none_or(|bytes| bytes > options.memory_limit) {
        return Err(Error::Invalid(
            "LSI numerical workspace exceeds configured memory limit".into(),
        ));
    }
    let scale = matrix.values().iter().copied().fold(0.0, f64::max);
    if scale == 0.0 {
        return Err(Error::Invalid("LSI requires a nonzero matrix".into()));
    }
    let operator = SparseOperator { matrix, scale };
    let mut state = options.seed;
    let mut basis = orthonormalize(
        (0..block)
            .map(|_| (0..cells).map(|_| random_coordinate(&mut state)).collect())
            .collect(),
    );
    let mut result = LsiResult {
        iterations: 0,
        converged: false,
        max_relative_residual: f64::INFINITY,
        singular_values: Vec::with_capacity(k),
        relative_residuals: Vec::with_capacity(k),
        barcodes: matrix.barcodes.clone(),
        feature_ids: matrix
            .features
            .iter()
            .map(|feature| feature.id.clone())
            .collect(),
        embeddings: Vec::with_capacity(k),
        loadings: Vec::with_capacity(k),
    };

    for iteration in 1..=options.max_iterations {
        let images: Vec<_> = basis
            .iter()
            .map(|column| operator.multiply(column))
            .collect();
        if images.len() < k {
            return Err(Error::Invalid(
                "requested LSI component count exceeds estimated rank".into(),
            ));
        }
        let rotations = projected_vectors(&images)?;
        result.iterations = iteration;
        result.singular_values.clear();
        result.relative_residuals.clear();
        result.embeddings.clear();
        result.loadings.clear();
        for rotation in rotations.iter().take(k) {
            let mut right = combine(&basis, rotation);
            let mut left = combine(&images, rotation);
            let projected_sigma = norm(&left);
            let previous = result.singular_values.first().copied().unwrap_or(0.0) / scale;
            if projected_sigma <= f64::EPSILON * previous.max(f64::MIN_POSITIVE)
                || projected_sigma == 0.0
            {
                return Err(Error::Invalid(
                    "requested LSI component count exceeds numerical rank".into(),
                ));
            }
            let sigma = projected_sigma * scale;
            if !sigma.is_finite() || sigma == 0.0 {
                return Err(Error::Invalid(
                    "LSI singular value is outside floating-point range".into(),
                ));
            }
            for value in &mut left {
                *value /= projected_sigma;
            }
            let mut residual = operator.transpose_multiply(&left);
            axpy(&mut residual, &right, -projected_sigma);
            let error = norm(&residual) / projected_sigma;

            let pivot = left
                .iter()
                .max_by(|a, b| a.abs().total_cmp(&b.abs()))
                .copied()
                .unwrap_or(0.0);
            let sign = if pivot < 0.0 { -1.0 } else { 1.0 };
            for value in &mut right {
                *value *= sign * sigma;
            }
            for value in &mut left {
                *value *= sign;
            }
            result.singular_values.push(sigma);
            result.relative_residuals.push(error);
            result.embeddings.push(right);
            result.loadings.push(left);
        }
        result.max_relative_residual = result
            .relative_residuals
            .iter()
            .copied()
            .fold(0.0, f64::max);
        result.converged = result.max_relative_residual <= options.tolerance;
        if result.converged || iteration == options.max_iterations {
            return Ok(result);
        }
        let left_basis = orthonormalize(images);
        basis = orthonormalize(
            left_basis
                .iter()
                .map(|column| operator.transpose_multiply(column))
                .collect(),
        );
    }
    unreachable!("validated positive iteration limit");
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
        })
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
        let result = lsi(&matrix, &early)?;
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
