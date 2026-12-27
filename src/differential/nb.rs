//! Sample-level NB2 GLMs with log offsets and regularized dispersion.

use std::{collections::BTreeSet, io::Write};

use super::design::{Comparison, DifferentialDesign, DispersionMethod, NbTest};
use crate::{Error, Result};

mod dispersion;
mod f_distribution;

pub(super) const MIN_DISPERSION: f64 = 1e-6;
const PRIOR_DF: f64 = 10.0;
const FIT_LIMIT: usize = 150;

struct ModelDesign {
    full: Vec<Vec<f64>>,
    null: Vec<Vec<f64>>,
    offsets: Vec<f64>,
}

impl ModelDesign {
    fn new(comparison: &Comparison<'_>, paired: bool) -> Result<Self> {
        let n = comparison.rows.len();
        let mut null = vec![vec![1.0]; n];
        if paired {
            let levels: BTreeSet<_> = comparison.rows.iter().map(|sample| sample.donor).collect();
            for donor in levels.into_iter().skip(1) {
                for (row, sample) in null.iter_mut().zip(&comparison.rows) {
                    row.push(f64::from(sample.donor == donor));
                }
            }
        }
        let levels: BTreeSet<_> = comparison
            .rows
            .iter()
            .filter_map(|sample| sample.batch)
            .collect();
        for batch in levels.into_iter().skip(1) {
            for (row, sample) in null.iter_mut().zip(&comparison.rows) {
                row.push(f64::from(sample.batch == Some(batch)));
            }
        }
        for (i, name) in comparison.covariate_names.iter().enumerate() {
            let values = comparison.rows.iter().map(|sample| sample.covariates[i]);
            let max = values.clone().map(f64::abs).fold(0.0, f64::max);
            if max == 0.0 {
                return Err(invalid(format!("numeric covariate {name} is constant")));
            }
            let mean = values.clone().map(|value| value / max).sum::<f64>() / n as f64;
            let spread = values
                .clone()
                .map(|value| (value / max - mean).abs())
                .fold(0.0, f64::max);
            if spread == 0.0 {
                return Err(invalid(format!("numeric covariate {name} is constant")));
            }
            for (row, value) in null.iter_mut().zip(values) {
                row.push((value / max - mean) / spread);
            }
        }
        let full = null
            .iter()
            .zip(&comparison.rows)
            .map(|(row, sample)| {
                let mut row = row.clone();
                row.push(f64::from(sample.treated));
                row
            })
            .collect::<Vec<_>>();
        if n <= full[0].len() {
            return Err(invalid(
                "negative binomial design has no residual degrees of freedom",
            ));
        }
        if scoring_step(&full, &vec![1.0; n], &vec![0.0; n]).is_none() {
            return Err(invalid(
                "negative binomial design is rank deficient. Check condition, batch, donor and covariate levels for confounding.",
            ));
        }
        let mut offsets: Vec<_> = comparison
            .rows
            .iter()
            .map(|sample| sample.exposure.ln())
            .collect();
        let mean = offsets.iter().sum::<f64>() / n as f64;
        for offset in &mut offsets {
            *offset -= mean;
        }
        Ok(Self {
            full,
            null,
            offsets,
        })
    }

    fn residual_df(&self) -> usize {
        self.full.len() - self.full[0].len()
    }
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

struct FeatureCounts {
    offsets: Vec<usize>,
    entries: Vec<(usize, u64)>,
}

impl FeatureCounts {
    fn new(comparison: &Comparison<'_>) -> Self {
        let matrix = comparison.matrix;
        let mut offsets = vec![0; matrix.features().len() + 1];
        for &column in &comparison.columns {
            for &row in matrix.view().segment(column).expect("selected column").0 {
                let row = row as usize;
                offsets[row + 1] += usize::from(comparison.contains_feature[row]);
            }
        }
        for row in 1..offsets.len() {
            offsets[row] += offsets[row - 1];
        }
        let mut cursors = offsets[..offsets.len() - 1].to_vec();
        let mut entries = vec![(0, 0); *offsets.last().expect("terminal feature offset")];
        for (sample, &column) in comparison.columns.iter().enumerate() {
            let (indices, counts) = matrix.view().segment(column).expect("selected column");
            for (&index, &count) in indices.iter().zip(counts) {
                let row = index as usize;
                if comparison.contains_feature[row] {
                    entries[cursors[row]] = (sample, count);
                    cursors[row] += 1;
                }
            }
        }
        Self { entries, offsets }
    }

    fn fill(&self, feature: usize, response: &mut [f64]) -> Result<()> {
        response.fill(0.0);
        for &(sample, count) in &self.entries[self.offsets[feature]..self.offsets[feature + 1]] {
            let value = count as f64;
            if value >= 18_446_744_073_709_551_616.0 || value as u64 != count {
                return Err(invalid(
                    "negative binomial model requires counts exactly representable as f64",
                ));
            }
            response[sample] = value;
        }
        Ok(())
    }
}

struct Fit {
    coefficients: Vec<f64>,
    means: Vec<f64>,
    deviance: f64,
}

fn dot(left: &[f64], right: &[f64]) -> f64 {
    left.iter().zip(right).map(|(x, y)| x * y).sum()
}

/// Cholesky factor of the Fisher information for independent observations.
fn fisher_cholesky(design: &[Vec<f64>], weights: &[f64]) -> Option<Vec<Vec<f64>>> {
    let p = design[0].len();
    let mut lower = vec![vec![0.0; p]; p];
    for (row, weight) in design.iter().zip(weights) {
        for i in 0..p {
            for j in 0..=i {
                lower[i][j] += row[i] * weight * row[j];
            }
        }
    }
    let floor = lower[0][0] * 1e-12;
    for i in 0..p {
        for j in 0..=i {
            let residual = lower[i][j] - dot(&lower[i][..j], &lower[j][..j]);
            if i == j {
                if !residual.is_finite() || residual <= floor {
                    return None;
                }
                lower[i][i] = residual.sqrt();
            } else {
                lower[i][j] = residual / lower[j][j];
            }
        }
    }
    Some(lower)
}

/// Solve (X'WX) step = X' score using a Cholesky factorization.
fn scoring_step(design: &[Vec<f64>], weights: &[f64], scores: &[f64]) -> Option<Vec<f64>> {
    let lower = fisher_cholesky(design, weights)?;
    let p = lower.len();
    let mut rhs = vec![0.0; p];
    for (row, score) in design.iter().zip(scores) {
        for i in 0..p {
            rhs[i] += row[i] * score;
        }
    }
    for i in 0..p {
        rhs[i] = (rhs[i] - dot(&lower[i][..i], &rhs[..i])) / lower[i][i];
    }
    for i in (0..p).rev() {
        let correction: f64 = (i + 1..p).map(|j| lower[j][i] * rhs[j]).sum();
        rhs[i] = (rhs[i] - correction) / lower[i][i];
    }
    rhs.iter().all(|x| x.is_finite()).then_some(rhs)
}

fn log_ratio(value: f64, baseline: f64) -> f64 {
    let relative = (value - baseline) / baseline;
    if relative.abs() < 0.5 {
        relative.ln_1p()
    } else {
        value.ln() - baseline.ln()
    }
}

fn evaluate(
    x: &[Vec<f64>],
    y: &[f64],
    offsets: &[f64],
    coefficients: &[f64],
    dispersion: f64,
    means: &mut [f64],
) -> Option<f64> {
    let mut half_deviance = 0.0;
    for ((design_row, &observed), (&offset, mean)) in x.iter().zip(y).zip(offsets.iter().zip(means))
    {
        let predicted = (dot(design_row, coefficients) + offset).exp();
        if !predicted.is_finite() || predicted < f64::MIN_POSITIVE {
            return None;
        }
        *mean = predicted;
        let log_term = if observed == 0.0 {
            0.0
        } else {
            observed * log_ratio(observed, predicted)
        };
        let correction = if dispersion == 0.0 {
            observed - predicted
        } else {
            let size = dispersion.recip();
            // Compute the difference before adding size to preserve low dispersion.
            let relative = (observed - predicted) / (predicted + size);
            let log_ratio = if relative.abs() < 0.5 {
                relative.ln_1p()
            } else {
                (observed + size).ln() - (predicted + size).ln()
            };
            (observed + size) * log_ratio
        };
        half_deviance += (log_term - correction).max(0.0);
    }
    half_deviance.is_finite().then_some(2.0 * half_deviance)
}

fn fit(x: &[Vec<f64>], y: &[f64], offsets: &[f64], dispersion: f64) -> Option<Fit> {
    let n = y.len();
    let p = x[0].len();
    let mut coefficients = vec![0.0; p];
    let maximum_offset = offsets.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let scaled_sum: f64 = offsets
        .iter()
        .map(|offset| (offset - maximum_offset).exp())
        .sum();
    coefficients[0] = y.iter().sum::<f64>().ln() - maximum_offset - scaled_sum.ln();
    let mut means = vec![0.0; n];
    let mut deviance = evaluate(x, y, offsets, &coefficients, dispersion, &mut means)?;
    let mut trial = vec![0.0; p];
    let mut trial_means = vec![0.0; n];
    let mut weights = vec![0.0; n];
    let mut scores = vec![0.0; n];
    for _ in 0..FIT_LIMIT {
        for (((weight, score), &observed), &mean) in
            weights.iter_mut().zip(&mut scores).zip(y).zip(&means)
        {
            let variance_multiplier = 1.0 + dispersion * mean;
            *weight = mean / variance_multiplier;
            *score = (observed - mean) / variance_multiplier;
        }
        let step = scoring_step(x, &weights, &scores)?;
        if step.iter().all(|value| value.abs() <= 1e-8) {
            return Some(Fit {
                coefficients,
                means,
                deviance,
            });
        }
        let mut scale = 1.0;
        loop {
            for ((candidate, &current), &delta) in trial.iter_mut().zip(&coefficients).zip(&step) {
                *candidate = current + scale * delta;
            }
            if let Some(next) = evaluate(x, y, offsets, &trial, dispersion, &mut trial_means)
                && next <= deviance + 64.0 * f64::EPSILON * (1.0 + deviance)
            {
                deviance = next;
                std::mem::swap(&mut coefficients, &mut trial);
                std::mem::swap(&mut means, &mut trial_means);
                break;
            }
            scale *= 0.5;
            if scale < 1e-10 {
                return None;
            }
        }
    }
    None
}

/// Survival function of chi-square with one degree of freedom, Q(1/2, x/2).
/// Use a convergent lower-tail series for small x and a continued fraction
/// for the upper tail to retain small p-values.
fn chi_square_tail(statistic: f64) -> f64 {
    let x = 0.5 * statistic;
    if x <= 0.0 {
        return 1.0;
    }
    let a = 0.5;
    let factor = (a * x.ln() - x - 0.5 * std::f64::consts::PI.ln()).exp();
    if x < 1.5 {
        let mut last = 1.0 / a;
        let mut sum = last;
        for term in 1..=100 {
            last *= x / (a + f64::from(term));
            sum += last;
            if last <= sum * f64::EPSILON {
                break;
            }
        }
        (1.0 - factor * sum).clamp(0.0, 1.0)
    } else {
        let mut b = x + 1.0 - a;
        let mut c = 1e100;
        let mut d = b.recip();
        let mut ratio = d;
        for term in 1..=100 {
            let term = f64::from(term);
            let coefficient = -term * (term - a);
            b += 2.0;
            d = (coefficient * d + b).max(1e-100).recip();
            c = (b + coefficient / c).max(1e-100);
            let delta = c * d;
            ratio *= delta;
            if (delta - 1.0).abs() <= 4.0 * f64::EPSILON {
                break;
            }
        }
        (factor * ratio).clamp(f64::MIN_POSITIVE, 1.0)
    }
}

struct Estimate {
    log2_change: f64,
    likelihood_ratio: f64,
    statistic: f64,
    quasi_dispersion: Option<f64>,
    p: f64,
}

struct RowResult {
    feature: usize,
    dispersion: f64,
    estimate: Option<Estimate>,
    boundary: bool,
    adjusted: f64,
}

fn all_zero_condition(comparison: &Comparison<'_>, response: &[f64]) -> bool {
    let mut positive = [false; 2];
    for (row, &value) in comparison.rows.iter().zip(response) {
        positive[usize::from(row.treated)] |= value > 0.0;
    }
    !positive.into_iter().all(|value| value)
}

pub(super) fn write_analysis(
    comparison: &Comparison<'_>,
    options: &DifferentialDesign,
    mut writer: impl Write,
) -> Result<()> {
    let design = ModelDesign::new(comparison, options.paired)?;
    let counts = FeatureCounts::new(comparison);
    let features: Vec<_> = comparison
        .contains_feature
        .iter()
        .enumerate()
        .filter_map(|(feature, &keep)| keep.then_some(feature))
        .collect();
    let mut response = vec![0.0; comparison.rows.len()];
    let method = options.nb_test.unwrap_or(if options.dispersion.is_some() {
        NbTest::Lrt
    } else {
        NbTest::QuasiLikelihood
    });
    let df = design.residual_df() as f64;
    let mut dispersions = Vec::new();
    let mut abundances = Vec::new();
    if options.dispersion.is_none() {
        for &feature in &features {
            counts.fill(feature, &mut response)?;
            let rates = || {
                response
                    .iter()
                    .zip(&design.offsets)
                    .filter(|&(&count, _)| count > 0.0)
                    .map(|(&count, &offset)| count.ln() - offset)
            };
            let maximum = rates().fold(f64::NEG_INFINITY, f64::max);
            let scaled_total = rates().map(|rate| (rate - maximum).exp()).sum::<f64>();
            abundances.push(maximum + (scaled_total / response.len() as f64).ln());
            let estimate = if all_zero_condition(comparison, &response) {
                None
            } else {
                match options.nb_dispersion {
                    DispersionMethod::Pearson => dispersion::pearson(&design, &response),
                    DispersionMethod::CoxReid => dispersion::cox_reid(&design, &response),
                }
            };
            dispersions.push(estimate);
        }
        if dispersions.iter().all(Option::is_none) {
            return Err(invalid(
                "no feature dispersion estimates are available. Use a justified fixed dispersion or review the count and design filters.",
            ));
        }
    }
    let trend = dispersion::trend(&abundances, &dispersions);
    let mut rows = Vec::with_capacity(features.len());
    for (index, feature) in features.into_iter().enumerate() {
        counts.fill(feature, &mut response)?;
        let dispersion = options.dispersion.unwrap_or_else(|| match method {
            NbTest::QuasiLikelihood => trend[index],
            NbTest::Lrt => dispersions[index].map_or(trend[index], |estimate| {
                let weight = df / (df + PRIOR_DF);
                (weight * estimate.ln() + (1.0 - weight) * trend[index].ln()).exp()
            }),
        });
        let boundary = all_zero_condition(comparison, &response);
        let estimate = if boundary {
            // A zero condition drives its coefficient to infinity under the log link.
            // Preserve the hypothesis and report why no finite coefficient exists.
            None
        } else {
            fit(&design.full, &response, &design.offsets, dispersion)
                .zip(fit(&design.null, &response, &design.offsets, dispersion))
                .and_then(|(full, null)| {
                    let ratio = null.deviance - full.deviance;
                    let tolerance = 1e-7 * (1.0 + null.deviance);
                    if ratio < -tolerance {
                        return None;
                    }
                    let ratio = ratio.max(0.0);
                    let log2_change = full.coefficients.last().expect("treatment coefficient")
                        / std::f64::consts::LN_2;
                    let quasi_dispersion = (method == NbTest::QuasiLikelihood)
                        .then(|| ((full.deviance + PRIOR_DF) / (df + PRIOR_DF)).max(1.0));
                    let statistic = ratio / quasi_dispersion.unwrap_or(1.0);
                    let p = match method {
                        NbTest::Lrt => chi_square_tail(statistic),
                        NbTest::QuasiLikelihood => {
                            f_distribution::upper_tail(statistic, df + PRIOR_DF)
                        }
                    };
                    Some(Estimate {
                        log2_change,
                        likelihood_ratio: ratio,
                        statistic,
                        quasi_dispersion,
                        p,
                    })
                })
        };
        rows.push(RowResult {
            feature,
            dispersion,
            estimate,
            boundary,
            adjusted: 1.0,
        });
    }

    let mut order: Vec<_> = (0..rows.len()).collect();
    let p_value = |row: &RowResult| row.estimate.as_ref().map_or(1.0, |estimate| estimate.p);
    order.sort_unstable_by(|&l, &r| p_value(&rows[l]).total_cmp(&p_value(&rows[r])));
    let hypotheses = order.len() as f64;
    let mut adjusted = 1.0_f64;
    for (rank, feature) in order.into_iter().enumerate().rev() {
        let row = &mut rows[feature];
        adjusted = adjusted.min(hypotheses / (rank + 1) as f64 * p_value(row));
        row.adjusted = adjusted;
    }
    let failures = rows.iter().filter(|row| row.estimate.is_none()).count();
    if failures == rows.len() {
        return Err(invalid(
            "negative binomial model did not converge for any retained feature",
        ));
    }
    let boundary = rows.iter().filter(|row| row.boundary).count();
    let method_name = match method {
        NbTest::Lrt => "lrt",
        NbTest::QuasiLikelihood => "quasi-likelihood",
    };
    let test_df = if method == NbTest::QuasiLikelihood {
        (df + PRIOR_DF).to_string()
    } else {
        "NA".to_owned()
    };
    eprintln!(
        "Negative binomial GLM used {method_name} for {} features. Boundary fits: {boundary}. Nonconverged fits: {}. Residual degrees of freedom: {df}.",
        rows.len(),
        failures - boundary
    );
    if options.dispersion.is_none() || method == NbTest::QuasiLikelihood {
        eprintln!(
            "Experimental dispersion or quasi-likelihood inference. Calibrate error rates on assay-matched replicates before drawing biological conclusions."
        );
    }
    writeln!(
        writer,
        "feature_id\tlog2_rate_ratio\tdispersion\tlikelihood_ratio\tp_value\tq_value\tfit_status\tnb_test\ttest_statistic\tquasi_dispersion\tdenominator_df"
    )?;
    for row in rows {
        let id = &comparison.matrix.features()[row.feature].id;
        if let Some(estimate) = row.estimate {
            let quasi = estimate
                .quasi_dispersion
                .map_or_else(|| "NA".to_owned(), |x| x.to_string());
            writeln!(
                writer,
                "{id}\t{}\t{}\t{}\t{}\t{}\tconverged\t{method_name}\t{}\t{quasi}\t{test_df}",
                estimate.log2_change,
                row.dispersion,
                estimate.likelihood_ratio,
                estimate.p,
                row.adjusted,
                estimate.statistic
            )?;
        } else {
            let status = if row.boundary {
                "boundary-all-zero-condition"
            } else {
                "nonconverged"
            };
            writeln!(
                writer,
                "{id}\tNA\t{}\tNA\tNA\tNA\t{status}\t{method_name}\tNA\tNA\t{test_df}",
                row.dispersion
            )?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chi_square_tail_matches_common_and_rare_reference_quantiles() {
        for (statistic, expected) in [
            (0.0, 1.0),
            (1.0, 0.317_310_507_862_914_1),
            (3.841_458_820_694_124, 0.05),
            (100.0, 1.523_970_604_832_105e-23),
        ] {
            assert!((chi_square_tail(statistic) / expected - 1.0).abs() < 2e-13);
        }
    }

    #[test]
    fn two_equal_exposure_groups_fit_their_arithmetic_means() {
        let y = [16.0, 24.0, 18.0, 22.0, 72.0, 88.0, 76.0, 84.0];
        let x: Vec<_> = (0..8).map(|i| vec![1.0, f64::from(i >= 4)]).collect();
        let offset = [0.0; 8];
        let fit = fit(&x, &y, &offset, 0.1).unwrap();
        assert!((fit.coefficients[1] - 4.0_f64.ln()).abs() < 1e-8);
        assert!(fit.means[..4].iter().all(|m| (m - 20.0).abs() < 1e-7));
        assert!(fit.means[4..].iter().all(|m| (m - 80.0).abs() < 1e-7));
    }
}
