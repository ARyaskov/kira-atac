//! Resolve a comparison from keyed sample and pseudobulk metadata.

use std::{
    collections::{BTreeMap, HashSet},
    io::Write,
    path::PathBuf,
};

use clap::{Args, ValueEnum};

use super::{
    DifferentialOptions, Normalization, combinations_within, size_factors::effective_library_sizes,
    test_selected, write_tsv,
};
use crate::{Error, Result, matrix::AccessibilityMatrix, pseudobulk::Metadata};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, ValueEnum)]
pub enum DifferentialMethod {
    #[default]
    Permutation,
    NegativeBinomial,
}

/// Dispersion estimator used when a fixed value is absent.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, ValueEnum)]
pub enum DispersionMethod {
    #[default]
    Pearson,
    CoxReid,
}

/// The reference distribution used to test the NB condition effect.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum NbTest {
    Lrt,
    QuasiLikelihood,
    /// Experimental two-sided QL test with estimated residual-scale moderation.
    ModeratedQl,
}

/// Direction of the prespecified condition alternative for NB inference.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, ValueEnum)]
pub enum NbAlternative {
    #[default]
    TwoSided,
    Greater,
    Less,
}

/// CLI options shared by the differential methods.
#[derive(Args, Clone, Debug)]
pub struct DifferentialDesign {
    /// Select one value of a pseudobulk grouping column. Repeat for several columns.
    #[arg(long, value_name = "FIELD=VALUE")]
    pub stratum: Vec<String>,
    /// Sample metadata column identifying biological donors. Auto-detects donor_id.
    #[arg(long)]
    pub donor_column: Option<String>,
    /// Compare paired donors with one sample from each condition per donor.
    #[arg(long)]
    pub paired: bool,
    /// Sample metadata column identifying a categorical batch. Optional for the NB model.
    #[arg(long)]
    pub batch_column: Option<String>,
    /// Numeric sample metadata covariate. Repeat to add multiple covariates.
    #[arg(long)]
    pub covariate: Vec<String>,
    /// Write the selected samples and the fitted design in matrix column order.
    #[arg(long)]
    pub design_out: Option<PathBuf>,
    /// Export selected raw pseudobulk counts as a MEX directory for external models.
    #[arg(long)]
    pub counts_out: Option<PathBuf>,
    /// Minimum total count across the selected samples, independent of condition.
    #[arg(long, default_value_t = 0)]
    pub min_total_count: u64,
    /// Minimum number of selected samples with nonzero counts, independent of condition.
    #[arg(long, default_value_t = 0)]
    pub min_nonzero_samples: usize,
    /// Statistical model for the supplied biological replicates.
    #[arg(long, value_enum, default_value = "permutation")]
    pub method: DifferentialMethod,
    /// Positive sample exposure from metadata for either model.
    #[arg(long)]
    pub exposure_column: Option<String>,
    /// Estimate library exposures from count totals, TMM, or median ratios.
    #[arg(long, value_enum, default_value = "total-count")]
    pub normalization: Normalization,
    /// One stable peak ID per line for estimating library exposures.
    #[arg(long)]
    pub normalization_features: Option<PathBuf>,
    /// Parallel workers for exact or Monte Carlo feature statistics.
    #[arg(long, default_value_t = 1)]
    pub permutation_threads: usize,
    /// NB test. Defaults to QL with estimated dispersion and LRT with fixed dispersion.
    #[arg(long, value_enum)]
    pub nb_test: Option<NbTest>,
    /// With paired moderated QL, require the effect to survive each donor omission.
    #[arg(long)]
    pub nb_donor_guard: bool,
    /// Export one independent paired null cohort as a JSON line instead of feature results.
    #[arg(long, conflicts_with = "nb_null_reference")]
    pub nb_null_summary: bool,
    /// Calibrate paired moderated QL against independent null cohorts (JSON lines). Repeat for distinct strata.
    #[arg(long, value_name = "FILE")]
    pub nb_null_reference: Vec<PathBuf>,
    /// Prespecified NB alternative for the treated-to-control rate ratio.
    #[arg(long, value_enum, default_value = "two-sided")]
    pub nb_alternative: NbAlternative,
    /// Feature dispersion estimator for the NB model.
    #[arg(long, value_enum, default_value = "pearson")]
    pub nb_dispersion: DispersionMethod,
    /// Fixed NB2 dispersion. By default estimate and moderate feature dispersions.
    #[arg(long)]
    pub dispersion: Option<f64>,
}

impl Default for DifferentialDesign {
    fn default() -> Self {
        Self {
            stratum: Vec::new(),
            donor_column: None,
            paired: false,
            batch_column: None,
            covariate: Vec::new(),
            design_out: None,
            counts_out: None,
            min_total_count: 0,
            min_nonzero_samples: 0,
            method: DifferentialMethod::Permutation,
            exposure_column: None,
            normalization: Normalization::TotalCount,
            normalization_features: None,
            permutation_threads: 1,
            nb_test: None,
            nb_donor_guard: false,
            nb_null_summary: false,
            nb_null_reference: Vec::new(),
            nb_alternative: NbAlternative::TwoSided,
            nb_dispersion: DispersionMethod::Pearson,
            dispersion: None,
        }
    }
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

#[derive(Debug)]
pub(super) struct Comparison<'a> {
    pub matrix: &'a AccessibilityMatrix,
    pub columns: Vec<usize>,
    pub contains_feature: Vec<bool>,
    pub rows: Vec<Sample<'a>>,
    pub covariate_names: &'a [String],
    normalization: String,
    permutation_threads: usize,
    pub(super) strata: BTreeMap<&'a str, &'a str>,
}

#[derive(Debug)]
pub(super) struct Sample<'a> {
    pub group_id: &'a str,
    pub sample_id: &'a str,
    pub donor: &'a str,
    pub condition: &'a str,
    pub treated: bool,
    pub batch: Option<&'a str>,
    pub covariates: Vec<f64>,
    pub exposure: f64,
}

fn present<'a>(metadata: &'a Metadata, field: &str) -> Option<&'a str> {
    metadata
        .headers()
        .iter()
        .find(|name| *name == field)
        .map(String::as_str)
}

fn number(value: &str, field: &str, sample: &str) -> Result<f64> {
    value
        .parse::<f64>()
        .ok()
        .filter(|number| number.is_finite())
        .ok_or_else(|| invalid(format!("sample {sample} has an invalid number in {field}")))
}

impl<'a> Comparison<'a> {
    fn new(
        matrix: &'a AccessibilityMatrix,
        groups: &'a Metadata,
        samples: &'a Metadata,
        contrast: &'a str,
        options: &DifferentialOptions,
        design: &'a DifferentialDesign,
    ) -> Result<Self> {
        let contrast_fields: Vec<_> = contrast.split(',').collect();
        let [field, treated, control] = contrast_fields.as_slice() else {
            return Err(invalid("contrast requires field,treated,control"));
        };
        if treated == control || contrast_fields.iter().any(|value| value.is_empty()) {
            return Err(invalid(
                "contrast fields must be nonempty and condition labels must differ",
            ));
        }
        if options.min_replicates < 2 {
            return Err(invalid(
                "differential testing requires at least two biological replicates per condition",
            ));
        }
        let donor_field = design
            .donor_column
            .as_deref()
            .or(present(samples, "donor_id"));
        let batch_field = design.batch_column.as_deref().or(present(samples, "batch"));
        if design.paired && donor_field.is_none() {
            return Err(invalid("paired comparison requires donor metadata"));
        }
        if design.method == DifferentialMethod::Permutation
            && (design.paired
                || design.batch_column.is_some()
                || !design.covariate.is_empty()
                || design.dispersion.is_some()
                || design.nb_donor_guard
                || design.nb_null_summary
                || !design.nb_null_reference.is_empty()
                || design.nb_test.is_some()
                || design.nb_alternative != NbAlternative::TwoSided
                || design.nb_dispersion != DispersionMethod::Pearson)
        {
            return Err(invalid(
                "pairing, batch adjustment, covariates, and NB test settings require --method negative-binomial",
            ));
        }
        if design.method == DifferentialMethod::NegativeBinomial && design.permutation_threads != 1
        {
            return Err(invalid(
                "--permutation-threads requires the permutation method",
            ));
        }
        if design.exposure_column.is_some()
            && (design.normalization != Normalization::TotalCount
                || design.normalization_features.is_some())
        {
            return Err(invalid(
                "external exposures cannot be combined with normalization features or size factors",
            ));
        }
        if design.dispersion.is_some() && design.nb_dispersion != DispersionMethod::Pearson {
            return Err(invalid(
                "fixed NB dispersion conflicts with a dispersion estimator",
            ));
        }
        if design.dispersion.is_some_and(|value| {
            !value.is_finite() || value < super::nb::MIN_DISPERSION || !value.recip().is_finite()
        }) {
            return Err(invalid(
                "NB dispersion must be finite and at least 0.000001",
            ));
        }
        let mut design_fields = HashSet::from([*field]);
        for name in donor_field
            .into_iter()
            .chain(batch_field)
            .chain(design.exposure_column.as_deref())
            .chain(design.covariate.iter().map(String::as_str))
        {
            if !design_fields.insert(name) || present(samples, name).is_none() {
                return Err(invalid(format!(
                    "missing or repeated sample design field {name}"
                )));
            }
        }
        let stratum_fields: Vec<_> = groups
            .headers()
            .iter()
            .map(String::as_str)
            .filter(|&name| {
                name != "group_id"
                    && name != "sample_id"
                    && name != "cell_count"
                    && !design_fields.contains(name)
            })
            .collect();
        let mut selected = BTreeMap::new();
        for selector in &design.stratum {
            let (name, value) = selector
                .split_once('=')
                .ok_or_else(|| invalid("stratum requires FIELD=VALUE"))?;
            if value.is_empty()
                || !stratum_fields.contains(&name)
                || selected.insert(name, value).is_some()
            {
                return Err(invalid(format!(
                    "invalid or repeated stratum selector {selector}"
                )));
            }
        }

        let mut rows = Vec::new();
        let mut columns = Vec::new();
        let mut strata = BTreeMap::new();
        let mut sample_ids = HashSet::new();
        let mut donors = BTreeMap::<&str, [usize; 2]>::new();
        for (column, group_id) in matrix.barcodes().iter().enumerate() {
            let mut excluded = false;
            for (&name, &expected) in &selected {
                if groups.value(group_id, name)? != expected {
                    excluded = true;
                    break;
                }
            }
            if excluded {
                continue;
            }
            let sample_id = groups.value(group_id, "sample_id")?;
            let condition = samples.value(sample_id, field)?;
            let is_treated = condition == *treated;
            if !is_treated && condition != *control {
                return Err(invalid(format!(
                    "sample {sample_id} carries condition {condition} outside the contrast"
                )));
            }
            for &name in &design_fields {
                if present(groups, name).is_some()
                    && name != "sample_id"
                    && groups.value(group_id, name)? != samples.value(sample_id, name)?
                {
                    return Err(invalid(format!(
                        "group {group_id} disagrees with sample {sample_id} in {name}"
                    )));
                }
            }
            for &name in &stratum_fields {
                let value = groups.value(group_id, name)?;
                if strata.insert(name, value).is_some_and(|old| old != value) {
                    return Err(invalid(format!(
                        "differential comparison mixes strata in {name}. Select one value with --stratum {name}=VALUE"
                    )));
                }
            }
            if !sample_ids.insert(sample_id) {
                return Err(invalid(format!(
                    "sample {sample_id} has multiple pseudobulk columns. Use one stratum per comparison."
                )));
            }
            let donor = donor_field.map_or(Ok(sample_id), |name| samples.value(sample_id, name))?;
            donors.entry(donor).or_default()[usize::from(is_treated)] += 1;
            let batch = batch_field
                .map(|name| samples.value(sample_id, name))
                .transpose()?;
            let covariates = design
                .covariate
                .iter()
                .map(|name| number(samples.value(sample_id, name)?, name, sample_id))
                .collect::<Result<Vec<_>>>()?;
            let depth: u128 = matrix
                .view()
                .segment(column)
                .expect("selected column")
                .1
                .iter()
                .copied()
                .map(u128::from)
                .sum();
            if depth == 0 {
                return Err(invalid(format!(
                    "differential sample {sample_id} has zero library total"
                )));
            }
            let exposure = if let Some(name) = design.exposure_column.as_deref() {
                number(samples.value(sample_id, name)?, name, sample_id)?
            } else {
                depth as f64
            };
            if exposure <= 0.0 {
                return Err(invalid(format!(
                    "sample {sample_id} requires a positive exposure"
                )));
            }
            rows.push(Sample {
                group_id,
                sample_id,
                donor,
                condition,
                treated: is_treated,
                batch,
                covariates,
                exposure,
            });
            columns.push(column);
        }
        if rows.is_empty() {
            return Err(invalid("no pseudobulk columns match the specified stratum"));
        }
        for (donor, counts) in &donors {
            if design.paired {
                if *counts != [1, 1] {
                    return Err(invalid(format!(
                        "paired donor {donor} requires one sample in each condition"
                    )));
                }
            } else if counts.iter().sum::<usize>() != 1 {
                return Err(invalid(format!(
                    "donor {donor} has repeated samples. Use a paired design for complete matched pairs or aggregate technical replicates first."
                )));
            }
        }
        if design.method == DifferentialMethod::Permutation
            && rows
                .iter()
                .map(|row| row.batch)
                .collect::<HashSet<_>>()
                .len()
                > 1
        {
            return Err(invalid(
                "samples span multiple batches. Use --method negative-binomial to model batch.",
            ));
        }
        let treated = rows.iter().filter(|row| row.treated).count();
        let control = rows.len() - treated;
        if treated.min(control) < options.min_replicates {
            return Err(invalid(format!(
                "differential comparison requires {} biological replicates per condition, found {treated} treated and {control} control",
                options.min_replicates
            )));
        }
        if design.exposure_column.is_none()
            && (design.normalization != Normalization::TotalCount
                || design.normalization_features.is_some())
        {
            let exposures = effective_library_sizes(
                matrix,
                &columns,
                design.normalization,
                design.normalization_features.as_deref(),
            )?;
            for (row, exposure) in rows.iter_mut().zip(exposures) {
                row.exposure = exposure;
            }
        }
        let normalization = design.exposure_column.as_ref().map_or_else(
            || {
                let method = design
                    .normalization
                    .to_possible_value()
                    .expect("normalization name");
                let suffix = if design.normalization_features.is_some() {
                    ":stable-features"
                } else {
                    ""
                };
                format!("{}{suffix}", method.get_name())
            },
            |name| format!("external:{name}"),
        );
        let mut row_totals = vec![(0u128, 0usize); matrix.features().len()];
        for column in &columns {
            let (indices, values) = matrix.view().segment(*column).expect("selected column");
            for (&index, &value) in indices.iter().zip(values) {
                let stat = &mut row_totals[index as usize];
                stat.0 += u128::from(value);
                stat.1 += 1;
            }
        }
        let contains_feature = row_totals
            .into_iter()
            .map(|(total, nonzero)| {
                total >= u128::from(design.min_total_count)
                    && nonzero >= design.min_nonzero_samples
                    && (design.method != DifferentialMethod::NegativeBinomial || total != 0)
            })
            .collect::<Vec<_>>();
        if !contains_feature.iter().any(|keep| *keep) {
            return Err(invalid(
                "no features pass the condition-independent count filter",
            ));
        }
        Ok(Self {
            matrix,
            columns,
            contains_feature,
            rows,
            covariate_names: &design.covariate,
            normalization,
            permutation_threads: design.permutation_threads,
            strata,
        })
    }

    fn selected_counts(&self) -> Result<AccessibilityMatrix> {
        let matrix = self.matrix;
        let mut offsets = vec![0];
        let mut indices = Vec::new();
        let mut values = Vec::new();
        for &column in &self.columns {
            let (rows, counts) = matrix.view().segment(column).expect("selected column");
            indices.extend_from_slice(rows);
            values.extend_from_slice(counts);
            offsets.push(indices.len() as u64);
        }
        let mut subset = AccessibilityMatrix::from_compact(
            matrix.features().to_vec(),
            self.columns
                .iter()
                .map(|&col| matrix.barcodes()[col].clone())
                .collect(),
            offsets,
            indices,
            values,
        )?;
        subset.provenance = matrix.provenance().cloned();
        Ok(subset)
    }

    fn permutation(&self, options: &DifferentialOptions, writer: &mut dyn Write) -> Result<()> {
        let conditions: Vec<_> = self.rows.iter().map(|row| row.treated).collect();
        let treated = conditions.iter().filter(|&&value| value).count();
        let exposures: Vec<_> = self.rows.iter().map(|row| row.exposure).collect();
        let results = test_selected(
            self.matrix,
            &self.columns,
            &conditions,
            Some(&self.contains_feature),
            Some(&exposures),
            options,
            self.permutation_threads,
        )?;
        let floor = match combinations_within(conditions.len(), treated, options.permutations) {
            Some(assignments) => {
                (if treated == conditions.len() - treated {
                    2.0
                } else {
                    1.0
                }) / assignments as f64
            }
            None => 1.0 / (options.permutations + 1) as f64,
        };
        eprintln!(
            "Minimum attainable permutation p-value: {floor}. Tested features: {}.",
            results.len()
        );
        write_tsv(&results, writer)
    }

    pub fn write_design(&self, mut writer: impl Write) -> Result<()> {
        write!(
            writer,
            "group_id\tsample_id\tdonor_id\tcondition\ttreated\tbatch\texposure\tnormalization"
        )?;
        for name in self.strata.keys() {
            write!(writer, "\tstratum[{name}]")?;
        }
        for name in self.covariate_names {
            write!(writer, "\tcovariate[{name}]")?;
        }
        writeln!(writer)?;
        for sample in &self.rows {
            write!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                sample.group_id,
                sample.sample_id,
                sample.donor,
                sample.condition,
                u8::from(sample.treated),
                sample.batch.unwrap_or("NA"),
                sample.exposure,
                self.normalization
            )?;
            for value in self.strata.values() {
                write!(writer, "\t{value}")?;
            }
            for value in &sample.covariates {
                write!(writer, "\t{value}")?;
            }
            writeln!(writer)?;
        }
        writer.flush()?;
        Ok(())
    }
}

pub fn analyze(
    matrix: &AccessibilityMatrix,
    groups: &Metadata,
    samples: &Metadata,
    contrast: &str,
    options: &DifferentialOptions,
    design: &DifferentialDesign,
    writer: &mut dyn Write,
) -> Result<()> {
    let comparison = Comparison::new(matrix, groups, samples, contrast, options, design)?;
    if let Some(path) = &design.counts_out {
        if path.symlink_metadata().is_ok() {
            return Err(invalid(format!(
                "counts output already exists: {}",
                path.display()
            )));
        }
        if design
            .design_out
            .as_ref()
            .is_some_and(|design_path| design_path.starts_with(path))
        {
            return Err(invalid(
                "place the design file outside of the new counts directory",
            ));
        }
    }
    let design_file = design
        .design_out
        .as_deref()
        .map(|destination| -> Result<_> {
            if destination.symlink_metadata().is_ok() {
                return Err(invalid(format!(
                    "design output already exists: {}",
                    destination.display()
                )));
            }
            let parent = destination
                .parent()
                .filter(|path| !path.as_os_str().is_empty())
                .unwrap_or(std::path::Path::new("."));
            let mut temporary = tempfile::NamedTempFile::new_in(parent)?;
            comparison.write_design(std::io::BufWriter::new(temporary.as_file_mut()))?;
            temporary.as_file().sync_all()?;
            Ok((destination, temporary))
        })
        .transpose()?;
    match design.method {
        DifferentialMethod::Permutation => comparison.permutation(options, &mut *writer)?,
        DifferentialMethod::NegativeBinomial => {
            super::nb::write_analysis(&comparison, design, &mut *writer)?
        }
    }
    writer.flush()?;
    if let Some(path) = &design.counts_out {
        if comparison.columns.len() == comparison.matrix.barcodes().len() {
            comparison.matrix.write_mex(path)?;
        } else {
            comparison.selected_counts()?.write_mex(path)?;
        }
    }
    if let Some((path, temporary)) = design_file {
        temporary
            .persist_noclobber(path)
            .map_err(|error| error.error)?;
    }
    Ok(())
}
