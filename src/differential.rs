//! Two-group differential accessibility for pseudobulk samples.
//!
//! The checked sample design can also dispatch a negative binomial GLM.
//!
//! The permutation test below assumes independent samples.
//!
//! The response is log2(1 + counts per million), with the column sum as the
//! library total. The statistic is the treated-minus-control sample mean,
//! assigning equal weight to each biological sample. The null distribution
//! permutes whole-sample labels under exchangeability. Use samples from one
//! comparable cell population with a valid, unblocked two-group design.
//!
//! The method assumes that the supplied columns are independent biological
//! replicates. Repeated donors, technical replicates, paired or blocked
//! designs, confounding, and covariate adjustment require another method.
//! Depth normalization is compositional, so the test concerns relative
//! accessibility. Multiple testing uses Benjamini–Hochberg across all supplied
//! features, whose usual FDR guarantee assumes independence or suitable
//! positive dependence.

use std::{f64::consts::LN_2, fmt, io::Write};

use crate::{Error, Result, matrix::AccessibilityMatrix};

mod design;
mod nb;
mod permutation;
mod size_factors;

pub use design::{
    DifferentialDesign, DifferentialMethod, DispersionMethod, NbAlternative, NbTest, analyze,
};
pub use size_factors::Normalization;

#[derive(Clone, Copy, Debug)]
pub struct DifferentialOptions {
    /// Minimum samples in each condition. Must be at least two.
    pub min_replicates: usize,
    /// Exact enumeration budget or number of Monte Carlo draws.
    pub permutations: usize,
    /// Seed for Monte Carlo sample-label permutations.
    pub seed: u64,
}

impl Default for DifferentialOptions {
    fn default() -> Self {
        Self {
            min_replicates: 2,
            permutations: 9_999,
            seed: 0,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PermutationMethod {
    Exact,
    MonteCarlo,
}

impl fmt::Display for PermutationMethod {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Exact => "exact",
            Self::MonteCarlo => "monte-carlo",
        })
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct DifferentialResult {
    pub feature_id: String,
    pub treated_replicates: usize,
    pub control_replicates: usize,
    pub treated_mean_log2_cpm1: f64,
    pub control_mean_log2_cpm1: f64,
    pub difference_log2_cpm1: f64,
    pub p_value: f64,
    pub q_value: f64,
    pub permutation_method: PermutationMethod,
    pub permutations: usize,
}

/// Test raw pseudobulk counts. Condition `true` labels treatment.
pub fn test(
    matrix: &AccessibilityMatrix,
    conditions: &[bool],
    options: &DifferentialOptions,
) -> Result<Vec<DifferentialResult>> {
    if conditions.len() != matrix.barcodes().len() {
        return Err(Error::Invalid(
            "differential conditions must label every sample column".into(),
        ));
    }
    let columns: Vec<_> = (0..conditions.len()).collect();
    test_selected(matrix, &columns, conditions, None, None, options, 1)
}

fn test_selected(
    matrix: &AccessibilityMatrix,
    columns: &[usize],
    conditions: &[bool],
    keep: Option<&[bool]>,
    exposures: Option<&[f64]>,
    options: &DifferentialOptions,
    workers: usize,
) -> Result<Vec<DifferentialResult>> {
    if conditions.len() != columns.len() {
        return Err(Error::Invalid(
            "differential conditions must label every sample column".into(),
        ));
    }
    if options.min_replicates < 2 {
        return Err(Error::Invalid(
            "differential testing requires a minimum of two independent replicates per condition"
                .into(),
        ));
    }
    if options.permutations == 0 || options.permutations == usize::MAX {
        return Err(Error::Invalid(
            "invalid differential permutation budget".into(),
        ));
    }

    if !(1..=256).contains(&workers) {
        return Err(Error::Invalid(
            "permutation threads must be between 1 and 256".into(),
        ));
    }

    let treated = conditions.iter().filter(|&&value| value).count();
    let control = conditions.len() - treated;
    if treated.min(control) < options.min_replicates {
        return Err(Error::Invalid(format!(
            "differential comparison requires {} independent replicates per condition, found {treated} treated and {control} control",
            options.min_replicates
        )));
    }

    let retained: Vec<_> = matrix
        .features()
        .iter()
        .enumerate()
        .filter_map(|(row, feature)| keep.is_none_or(|mask| mask[row]).then_some((row, feature)))
        .collect();
    let mut dense_row = vec![None; matrix.features().len()];
    for (row, (original, _)) in retained.iter().enumerate() {
        dense_row[*original] = Some(row);
    }
    let values = log_normalize(matrix, columns, &dense_row, exposures)?;
    let mut means = [vec![0.0; retained.len()], vec![0.0; retained.len()]];
    let group_sizes = [control, treated];
    summarize(&values, conditions, group_sizes, &mut means);

    let exact = combinations_within(conditions.len(), treated, options.permutations);
    let (method, permutations) = match exact {
        Some(count) => (PermutationMethod::Exact, count),
        None => (PermutationMethod::MonteCarlo, options.permutations),
    };
    let mut results: Vec<_> = retained
        .into_iter()
        .enumerate()
        .map(|(row, (_, feature))| DifferentialResult {
            feature_id: feature.id.clone(),
            treated_replicates: treated,
            control_replicates: control,
            treated_mean_log2_cpm1: means[1][row],
            control_mean_log2_cpm1: means[0][row],
            difference_log2_cpm1: means[1][row] - means[0][row],
            p_value: 1.0,
            q_value: 1.0,
            permutation_method: method,
            permutations,
        })
        .collect();
    let thresholds: Vec<_> = results
        .iter()
        .map(|row| {
            // Means from mathematically tied labelings may differ in their final bits.
            let scale = (row.treated_mean_log2_cpm1 + row.control_mean_log2_cpm1).max(1.0);
            row.difference_log2_cpm1.abs() - 4.0 * f64::EPSILON * conditions.len() as f64 * scale
        })
        .collect();
    let tails = permutation::PermutationPlan {
        method,
        permutations,
        seed: options.seed,
        group_sizes,
    }
    .count(&values, &thresholds, workers)?;

    // Random labelings are sampled with replacement. Include the observed
    // labeling once in addition to the random draws, as in Phipson and Smyth.
    let offset = usize::from(method == PermutationMethod::MonteCarlo);
    for (result, count) in results.iter_mut().zip(tails) {
        result.p_value = (count + offset) as f64 / (permutations + offset) as f64;
    }
    adjust_bh(&mut results);
    Ok(results)
}

type NormalizedSample = Vec<(usize, f64)>;

fn log_normalize(
    matrix: &AccessibilityMatrix,
    columns: &[usize],
    dense_row: &[Option<usize>],
    exposures: Option<&[f64]>,
) -> Result<Vec<NormalizedSample>> {
    columns
        .iter()
        .enumerate()
        .map(|(index, &column)| {
            let (indices, values) = matrix.view().segment(column).expect("selected column");
            // The total includes excluded peaks. Filtering changes the tested family only.
            let exposure = exposures.map_or_else(
                || values.iter().copied().map(u128::from).sum::<u128>() as f64,
                |values| values[index],
            );
            if exposure == 0.0 {
                return Err(Error::Invalid(format!(
                    "differential sample {} has zero library total",
                    matrix.barcodes()[column]
                )));
            }
            let scale = 1_000_000.0 / exposure;
            if !scale.is_finite() || scale == 0.0 {
                return Err(Error::Invalid(format!(
                    "differential sample {} has invalid library exposure",
                    matrix.barcodes()[column]
                )));
            }
            Ok(indices
                .iter()
                .zip(values)
                .filter_map(|(&row, &value)| {
                    dense_row[row as usize].map(|row| (row, (value as f64 * scale).ln_1p() / LN_2))
                })
                .collect())
        })
        .collect()
}

fn summarize(
    values: &[NormalizedSample],
    labels: &[bool],
    group_sizes: [usize; 2],
    means: &mut [Vec<f64>; 2],
) {
    for group in means.iter_mut() {
        group.fill(0.0);
    }
    for (sample, &treated) in values.iter().zip(labels) {
        let sums = &mut means[usize::from(treated)];
        for &(row, value) in sample {
            sums[row] += value;
        }
    }
    for (group, size) in means.iter_mut().zip(group_sizes) {
        for sum in group {
            *sum /= size as f64;
        }
    }
}

fn combinations_within(n: usize, k: usize, limit: usize) -> Option<usize> {
    let small_group = k.min(n - k);
    let mut count = 1u128;
    for index in 1..=small_group {
        count = count * (n - small_group + index) as u128 / index as u128;
        if count > limit as u128 {
            return None;
        }
    }
    Some(count as usize)
}

fn next_combination(selected: &mut [usize], samples: usize) {
    let max_first = samples - selected.len();
    for index in (0..selected.len()).rev() {
        if selected[index] < max_first + index {
            selected[index] += 1;
            for suffix in index + 1..selected.len() {
                selected[suffix] = selected[suffix - 1] + 1;
            }
            break;
        }
    }
}

fn adjust_bh(results: &mut [DifferentialResult]) {
    let mut order: Vec<_> = (0..results.len()).collect();
    order.sort_unstable_by(|&a, &b| results[a].p_value.total_cmp(&results[b].p_value));
    let tests = results.len() as f64;
    let mut adjusted = 1.0f64;
    for (rank, row) in order.into_iter().enumerate().rev() {
        let result = &mut results[row];
        adjusted = adjusted.min(result.p_value * tests / (rank + 1) as f64);
        result.q_value = adjusted;
    }
}

/// Write per-feature effect sizes, raw p-values and BH-adjusted values.
pub fn write_tsv(results: &[DifferentialResult], mut writer: impl Write) -> Result<()> {
    writeln!(
        writer,
        "feature_id\ttreated_replicates\tcontrol_replicates\ttreated_mean_log2_cpm1\tcontrol_mean_log2_cpm1\tdifference_log2_cpm1\tp_value\tq_value\tpermutation_method\tpermutations"
    )?;
    for row in results {
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.feature_id,
            row.treated_replicates,
            row.control_replicates,
            row.treated_mean_log2_cpm1,
            row.control_mean_log2_cpm1,
            row.difference_log2_cpm1,
            row.p_value,
            row.q_value,
            row.permutation_method,
            row.permutations,
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::Feature;

    fn fixture<const N: usize>(columns: &[[u64; N]]) -> AccessibilityMatrix {
        let features = (0..N)
            .map(|index| Feature {
                contig: "chr1".into(),
                start: 10 * index as u64,
                end: 10 * index as u64 + 5,
                id: format!("peak{index}"),
            })
            .collect();
        let names = (0..columns.len())
            .map(|index| format!("sample{index}"))
            .collect();
        let mut offsets = vec![0];
        let (mut rows, mut values) = (Vec::new(), Vec::new());
        for column in columns {
            for (row, &value) in column.iter().enumerate() {
                if value > 0 {
                    rows.push(row);
                    values.push(value);
                }
            }
            offsets.push(values.len());
        }
        AccessibilityMatrix::from_csc(features, names, offsets, rows, values).unwrap()
    }

    #[test]
    fn exact_test_matches_all_six_labelings_and_bh() {
        let matrix = fixture(&[
            [90, 10, 10, 0],
            [90, 10, 10, 0],
            [10, 90, 10, 0],
            [10, 90, 10, 0],
        ]);
        let results = test(
            &matrix,
            &[true, true, false, false],
            &DifferentialOptions::default(),
        )
        .unwrap();

        // Of the six assignments, only the observed and reversed labels
        // place both high-valued samples in the same group.
        let expected_effect =
            (1.0f64 + 90_000_000.0 / 110.0).log2() - (1.0f64 + 10_000_000.0 / 110.0).log2();
        assert!((results[0].difference_log2_cpm1 - expected_effect).abs() < 1e-12);
        assert!((results[1].difference_log2_cpm1 + expected_effect).abs() < 1e-12);
        assert_eq!(
            results.iter().map(|row| row.p_value).collect::<Vec<_>>(),
            [1.0 / 3.0, 1.0 / 3.0, 1.0, 1.0],
        );
        assert_eq!(
            results.iter().map(|row| row.q_value).collect::<Vec<_>>(),
            [2.0 / 3.0, 2.0 / 3.0, 1.0, 1.0],
        );
        assert_eq!(results[0].permutation_method, PermutationMethod::Exact);
        assert_eq!(results[0].permutations, 6);
        assert_eq!(results[3].treated_mean_log2_cpm1, 0.0);
    }

    #[test]
    fn cpm_normalization_matches_proportions_at_different_sample_depths() {
        let matrix = fixture(&[[3, 1], [6, 2], [9, 3], [18, 6]]);
        let results = test(
            &matrix,
            &[true, true, false, false],
            &DifferentialOptions::default(),
        )
        .unwrap();
        assert!(
            results
                .iter()
                .all(|row| row.difference_log2_cpm1.abs() < 1e-12 && row.p_value == 1.0)
        );
    }

    #[test]
    fn monte_carlo_respects_budget_seed_and_plus_one_floor() {
        let matrix = fixture(&[[9, 1], [8, 2], [3, 7], [1, 9]]);
        let labels = [true, true, false, false];
        let options = DifferentialOptions {
            permutations: 3,
            seed: 17,
            ..DifferentialOptions::default()
        };
        let results = test(&matrix, &labels, &options).unwrap();
        assert_eq!(results, test(&matrix, &labels, &options).unwrap());
        assert_eq!(results[0].permutation_method, PermutationMethod::MonteCarlo);
        assert_eq!(results[0].permutations, 3);
        assert!(
            results
                .iter()
                .all(|row| row.p_value >= 0.25 && (row.p_value * 4.0).fract() == 0.0)
        );
    }

    #[test]
    fn rejects_insufficient_replicates_and_zero_depth_samples() {
        let matrix = fixture(&[[1], [2], [0], [4]]);
        let options = DifferentialOptions::default();
        let error = test(&matrix, &[true, false, false, false], &options).unwrap_err();
        assert!(error.to_string().contains("1 treated and 3 control"));
        let error = test(&matrix, &[true, true, false, false], &options).unwrap_err();
        assert!(error.to_string().contains("sample2 has zero library total"));
    }

    #[test]
    fn exact_enumeration_rejects_counts_above_budget_without_overflow() {
        assert_eq!(combinations_within(5, 2, 9), None);
        assert_eq!(combinations_within(5, 3, 10), Some(10));
        assert_eq!(combinations_within(usize::MAX, 999, usize::MAX - 1), None);
    }

    #[test]
    fn label_blocks_match_worker_counts_beyond_the_first_block() {
        let matrix = fixture(&[
            [1, 2, 3, 4],
            [5, 6, 7, 8],
            [3, 0, 6, 3],
            [4, 3, 2, 1],
            [2, 3, 0, 3],
            [2, 3, 3, 1],
            [7, 1, 2, 2],
            [8, 7, 2, 1],
        ]);
        let columns: Vec<_> = (0..8).collect();
        let conditions = [false, false, false, false, true, true, true, true];
        let keep = [true, false, true, true];
        for permutations in [64, 100] {
            let options = DifferentialOptions {
                permutations,
                seed: 111,
                ..Default::default()
            };
            let serial = test_selected(
                &matrix,
                &columns,
                &conditions,
                Some(&keep),
                None,
                &options,
                1,
            )
            .unwrap();
            let parallel = test_selected(
                &matrix,
                &columns,
                &conditions,
                Some(&keep),
                None,
                &options,
                3,
            )
            .unwrap();
            assert_eq!(serial, parallel);
            assert!(serial[0].permutations > 32);
        }
    }
}
