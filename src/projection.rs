//! Portable ATAC projections with frozen feature coordinates and IDF.
use crate::{
    Error, Result,
    matrix::{AccessibilityMatrix, CountingStrategy, numeric_error},
    normalization::{LsiOptions, TfidfOptions, solver},
};
use kira_matrix::{
    MatrixState, ProjectionContext, ProjectionModel, ProjectionPreprocessing,
    dataset::MeasurementUnit,
};
use std::{collections::HashMap, io::Write};

fn invalid(message: &str) -> Error {
    Error::Invalid(message.into())
}

fn context(matrix: &AccessibilityMatrix) -> Result<ProjectionContext> {
    let p = matrix
        .provenance()
        .ok_or_else(|| invalid("projection needs ATAC source metadata"))?;
    if p.pseudobulk || p.counting == CountingStrategy::Binary || p.reference.is_none() {
        return Err(invalid(
            "projection requires nonbinary single-cell counts and a reference label",
        ));
    }
    let release = serde_json::to_string(&(
        "atac-v1",
        p.counting,
        p.weight_by_support,
        &p.coordinate_state,
        p.deduplication,
        &p.sizes_sha256,
        &p.sequence_sha256,
    ))
    .map_err(numeric_error)?;
    Ok(ProjectionContext {
        annotation_release: release,
        reference_assembly: p.reference.clone(),
        feature_type: "Peaks".into(),
        input_state: MatrixState::Counts,
        source_unit: MeasurementUnit::Unknown,
        upstream: vec![],
    })
}

fn axis(matrix: &AccessibilityMatrix) -> Result<Vec<String>> {
    matrix
        .features()
        .iter()
        .map(|f| serde_json::to_string(&(&f.id, &f.contig, f.start, f.end)).map_err(numeric_error))
        .collect()
}

pub fn fit(
    matrix: &AccessibilityMatrix,
    tf: &TfidfOptions,
    options: &LsiOptions,
) -> Result<ProjectionModel> {
    let model = ProjectionModel::fit_lsi(
        matrix.view().transpose(),
        axis(matrix)?,
        context(matrix)?,
        tf.scale,
        tf.method.into(),
        solver(options)?,
    )
    .map_err(numeric_error)?;
    let singular = model.singular_values();
    let floor =
        singular[0] * f64::EPSILON * matrix.features().len().max(matrix.barcodes().len()) as f64;
    if singular.iter().any(|&v| v <= floor) {
        return Err(invalid(
            "reference rank is below the requested component count",
        ));
    }
    Ok(model)
}

pub fn project(
    model: &ProjectionModel,
    matrix: &AccessibilityMatrix,
    memory_bytes: usize,
    mut writer: impl Write,
) -> Result<()> {
    let ProjectionPreprocessing::Lsi(tf) = model.preprocessing() else {
        return Err(invalid("expected an LSI model"));
    };
    let context = context(matrix)?;
    let query = axis(matrix)?;
    let features = model.features();
    if query.len() != features.len() || model.context() != &context {
        return Err(invalid("incompatible reference, assay or feature count"));
    }
    let by_key: HashMap<_, _> = query
        .iter()
        .enumerate()
        .map(|(i, id)| (id, i as u64))
        .collect();
    let order = features
        .iter()
        .map(|id| {
            by_key
                .get(id)
                .copied()
                .ok_or_else(|| invalid("missing peak or altered coordinates"))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut absent = vec![false; query.len()];
    for (&row, &idf) in order.iter().zip(tf.idf()) {
        absent[row as usize] = idf == 0.;
    }
    if matrix.view().indices().iter().any(|&r| absent[r as usize]) {
        return Err(invalid("detected a peak with undefined reference IDF"));
    }
    let limit = memory_bytes / 8;
    let scores = if query == features {
        model.transform(matrix.view().transpose(), features, &context, limit)
    } else {
        let cells: Vec<_> = (0..matrix.barcodes().len() as u64).collect();
        let aligned = matrix
            .view()
            .select(&order, &cells, memory_bytes / 16)
            .map_err(numeric_error)?;
        model.transform(aligned.view().transpose(), features, &context, limit)
    }
    .map_err(numeric_error)?;
    let k = model.singular_values().len();
    write!(writer, "barcode")?;
    for i in 1..=k {
        write!(writer, "\tLSI{i}")?;
    }
    writeln!(writer)?;
    for (name, row) in matrix.barcodes().iter().zip(scores.chunks_exact(k)) {
        write!(writer, "{name}")?;
        for score in row {
            write!(writer, "\t{score:e}")?;
        }
        writeln!(writer)?;
    }
    writer.flush()?;
    Ok(())
}
