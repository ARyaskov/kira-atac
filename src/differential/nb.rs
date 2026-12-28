//! Sample-level NB2 GLMs with log offsets and regularized dispersion.

use std::{
    collections::{BTreeMap, BTreeSet},
    io::Write,
};

use super::design::{Comparison, DifferentialDesign, DispersionMethod, NbAlternative, NbTest};
use crate::{Error, Result};

mod calibration;
mod dispersion;
mod f_distribution;
mod moderation;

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

/// The comparison has already validated one sample per condition per donor.
fn paired_rows(comparison: &Comparison<'_>) -> Vec<[usize; 2]> {
    let mut donors = BTreeMap::<_, [usize; 2]>::new();
    for (index, row) in comparison.rows.iter().enumerate() {
        donors.entry(row.donor).or_default()[usize::from(row.treated)] = index;
    }
    donors.into_values().collect()
}

enum FeatureFit<'a> {
    Full(&'a ModelDesign, &'a [f64]),
    Reduced(ModelDesign, Vec<f64>),
    NoContrast,
}

impl FeatureFit<'_> {
    fn design(&self) -> Option<(&ModelDesign, &[f64])> {
        match self {
            Self::Full(design, counts) => Some((design, counts)),
            Self::Reduced(design, counts) => Some((design, counts)),
            Self::NoContrast => None,
        }
    }
}

/// Choose a basis of the residual design, with treatment considered last.
/// Keep the original columns so the last fitted coefficient remains the log
/// rate ratio. Reorthogonalization stabilizes rank checks after row selection.
fn independent_columns(matrix: &[&Vec<f64>]) -> Vec<usize> {
    let mut basis = Vec::<Vec<f64>>::new();
    let mut independent = Vec::new();
    for column in 0..matrix[0].len() {
        let mut values: Vec<_> = matrix.iter().map(|row| row[column]).collect();
        for _ in 0..2 {
            for direction in &basis {
                let projection = dot(&values, direction);
                for (value, direction) in values.iter_mut().zip(direction) {
                    *value -= direction * projection;
                }
            }
        }
        let norm = dot(&values, &values).sqrt();
        if norm > (matrix.len() as f64).sqrt() * 1e-6 {
            values.iter_mut().for_each(|value| *value /= norm);
            basis.push(values);
            independent.push(column);
        }
    }
    independent
}

fn feature_fit<'a>(design: &'a ModelDesign, y: &'a [f64], pairs: &[[usize; 2]]) -> FeatureFit<'a> {
    // A donor intercept can make both means approach zero independently of
    // the contrast. At that limit the pair contributes zero to both deviances.
    // Single zero counts in otherwise informative pairs must be retained.
    let zero_pair = |&[control, treated]: &[usize; 2]| y[control] == 0.0 && y[treated] == 0.0;
    if !pairs.iter().any(zero_pair) {
        return FeatureFit::Full(design, y);
    }
    let mut rows: Vec<_> = pairs
        .iter()
        .filter(|pair| !zero_pair(pair))
        .flatten()
        .copied()
        .collect();
    if rows.is_empty() {
        return FeatureFit::NoContrast;
    }
    rows.sort_unstable();
    let original: Vec<_> = rows.iter().map(|&index| &design.full[index]).collect();
    let independent = independent_columns(&original);
    let contrast = design.null[0].len();
    if independent.last() != Some(&contrast) {
        return FeatureFit::NoContrast;
    }
    let full: Vec<Vec<f64>> = original
        .iter()
        .map(|row| independent.iter().map(|&column| row[column]).collect())
        .collect();
    let null = full
        .iter()
        .map(|row| row[..row.len() - 1].to_vec())
        .collect();
    let offsets = rows.iter().map(|&index| design.offsets[index]).collect();
    let counts = rows.iter().map(|&index| y[index]).collect();
    FeatureFit::Reduced(
        ModelDesign {
            full,
            null,
            offsets,
        },
        counts,
    )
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

// With one contrast, the signed square root of chi-square or F(1, df)
// uses the corresponding symmetric normal or Student t reference.
fn signed_tail(two_sided: f64, effect: f64, alternative: NbAlternative) -> f64 {
    match alternative {
        NbAlternative::TwoSided => two_sided,
        NbAlternative::Greater if effect > 0.0 => 0.5 * two_sided,
        NbAlternative::Less if effect < 0.0 => 0.5 * two_sided,
        NbAlternative::Greater | NbAlternative::Less if effect == 0.0 => 0.5,
        NbAlternative::Greater | NbAlternative::Less => 1.0 - 0.5 * two_sided,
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
    failure: &'static str,
    denominator_df: Option<f64>,
    adjusted: f64,
}

fn all_zero_condition(comparison: &Comparison<'_>, response: &[f64]) -> bool {
    let mut positive = [false; 2];
    for (row, &value) in comparison.rows.iter().zip(response) {
        positive[usize::from(row.treated)] |= value > 0.0;
    }
    !positive.into_iter().all(|value| value)
}

// Dropping a donor is equivalent to profiling out its all-zero pair.
// Keep original offsets, dispersion and full-model nuisance constraints.
fn donor_sensitive(
    design: &ModelDesign,
    response: &mut [f64],
    pairs: &[[usize; 2]],
    dispersion: f64,
    effect: f64,
) -> bool {
    if design.null[0].len() == pairs.len()
        && let Some(sensitive) = profile_sensitive(design, response, pairs, dispersion, effect)
    {
        return sensitive;
    }
    refit_sensitive(design, response, pairs, dispersion, effect)
}

// With only donor intercepts the profile score decreases in the log rate
// ratio. At half the full effect each donor contributes one independent
// term. The least favorable omission removes the largest signed term.
fn profile_sensitive(
    design: &ModelDesign,
    response: &[f64],
    pairs: &[[usize; 2]],
    dispersion: f64,
    effect: f64,
) -> Option<bool> {
    if effect == 0.0 {
        return Some(true);
    }
    let mut positive = [0, 0];
    let mut sum = 0.0;
    let mut largest = f64::NEG_INFINITY;
    let mut magnitude = 0.0;
    for &[a, b] in pairs {
        let (x, y) = (response[a], response[b]);
        if x + y == 0.0 {
            continue;
        }
        positive[0] += usize::from(x > 0.0);
        positive[1] += usize::from(y > 0.0);
        let r =
            (design.offsets[b] - design.offsets[a] + effect * std::f64::consts::LN_2 / 2.0).exp();
        let linear = 1.0 + r - dispersion * (x * r + y);
        let quadratic = 2.0 * dispersion * r;
        let root = linear.hypot(2.0 * (quadratic * (x + y)).sqrt());
        let u = if linear >= 0.0 {
            2.0 * (x + y) / (root + linear)
        } else {
            (root - linear) / (2.0 * quadratic)
        };
        let mu = r * u;
        if !mu.is_finite() || mu <= 0.0 {
            return None;
        }
        let score = effect.signum() * (y - mu) / (1.0 + dispersion * mu);
        sum += score;
        largest = largest.max(score);
        magnitude += (y + mu) / (1.0 + dispersion * mu);
    }
    if positive.contains(&1) || positive.contains(&0) {
        return Some(true);
    }
    let margin = sum - largest;
    // Fall back to explicit fits near numerical ties.
    (margin.abs() > 1e-8 * (1.0 + magnitude)).then_some(margin < 0.0)
}

fn refit_sensitive(
    design: &ModelDesign,
    response: &mut [f64],
    pairs: &[[usize; 2]],
    dispersion: f64,
    effect: f64,
) -> bool {
    for &[a, b] in pairs {
        let saved = (response[a], response[b]);
        if saved == (0.0, 0.0) {
            continue;
        }
        response[a] = 0.0;
        response[b] = 0.0;
        let omitted = feature_fit(design, response, pairs);
        let reduced = omitted.design().and_then(|(model, y)| {
            if ![0, 1]
                .into_iter()
                .all(|side| pairs.iter().any(|pair| response[pair[side]] > 0.0))
            {
                return None;
            }
            let fitted = fit(&model.full, y, &model.offsets, dispersion)?;
            Some(*fitted.coefficients.last()? / std::f64::consts::LN_2)
        });
        (response[a], response[b]) = saved;
        if !reduced
            .is_some_and(|v| v.is_finite() && v * effect > 0.0 && v.abs() > 0.5 * effect.abs())
        {
            return true;
        }
    }
    false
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
    if method == NbTest::ModeratedQl
        && (options.dispersion.is_some() || options.nb_alternative != NbAlternative::TwoSided)
    {
        return Err(invalid(
            "moderated QL requires estimated dispersion and a two-sided alternative",
        ));
    }
    if options.nb_donor_guard && (method != NbTest::ModeratedQl || !options.paired) {
        return Err(invalid(
            "donor guard requires --paired and --nb-test moderated-ql",
        ));
    }
    let calibrating = options.nb_null_summary || !options.nb_null_reference.is_empty();
    if calibrating
        && (method != NbTest::ModeratedQl
            || !options.paired
            || (options.nb_null_summary && !options.nb_null_reference.is_empty()))
    {
        return Err(invalid(
            "choose one null calibration mode with --paired --nb-test moderated-ql",
        ));
    }
    let pairs = if options.paired {
        paired_rows(comparison)
    } else {
        Vec::new()
    };
    let global_df = design.residual_df() as f64;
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
                feature_fit(&design, &response, &pairs)
                    .design()
                    .filter(|(model, _)| model.residual_df() != 0)
                    .and_then(|(model, counts)| match options.nb_dispersion {
                        DispersionMethod::Pearson => dispersion::pearson(model, counts),
                        DispersionMethod::CoxReid => dispersion::cox_reid(model, counts),
                    })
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
    let mut reduced = 0usize;
    for (index, feature) in features.into_iter().enumerate() {
        counts.fill(feature, &mut response)?;
        let feature_model = feature_fit(&design, &response, &pairs);
        reduced += usize::from(matches!(&feature_model, FeatureFit::Reduced(..)));
        let feature_design = feature_model.design();
        let df = feature_design.map(|(model, _)| model.residual_df() as f64);
        let dispersion = options.dispersion.unwrap_or_else(|| match method {
            NbTest::QuasiLikelihood | NbTest::ModeratedQl => trend[index],
            NbTest::Lrt => dispersions[index].map_or(trend[index], |estimate| {
                let df = df.unwrap_or(0.0);
                let weight = df / (df + PRIOR_DF);
                (weight * estimate.ln() + (1.0 - weight) * trend[index].ln()).exp()
            }),
        });
        let failure = if all_zero_condition(comparison, &response) {
            "boundary-all-zero-condition"
        } else if feature_design.is_none() {
            "nonestimable-contrast"
        } else {
            "nonconverged"
        };
        let estimate = feature_design
            .filter(|_| failure == "nonconverged")
            .and_then(|(model, response)| {
                fit(&model.full, response, &model.offsets, dispersion).zip(fit(
                    &model.null,
                    response,
                    &model.offsets,
                    dispersion,
                ))
            })
            .and_then(|(full, null)| {
                let df = df.expect("df from successful full design");
                let ratio = null.deviance - full.deviance;
                let tolerance = 1e-7 * (1.0 + null.deviance);
                if ratio < -tolerance {
                    return None;
                }
                let ratio = ratio.max(0.0);
                let log2_change = full.coefficients.last().expect("treatment coefficient")
                    / std::f64::consts::LN_2;
                let quasi_dispersion = match method {
                    NbTest::QuasiLikelihood => {
                        Some(((full.deviance + PRIOR_DF) / (df + PRIOR_DF)).max(1.0))
                    }
                    NbTest::ModeratedQl => {
                        if df <= 0.0 {
                            return None;
                        }
                        Some(full.deviance / df)
                    }
                    NbTest::Lrt => None,
                };
                let statistic = ratio / quasi_dispersion.unwrap_or(1.0).max(1.0);
                let two_sided = match method {
                    // Finalize moderated tests jointly before ranking the family.
                    NbTest::ModeratedQl => 1.0,
                    NbTest::Lrt => chi_square_tail(statistic),
                    NbTest::QuasiLikelihood => f_distribution::upper_tail(statistic, df + PRIOR_DF),
                };
                let p = signed_tail(two_sided, log2_change, options.nb_alternative);
                Some(Estimate {
                    log2_change,
                    likelihood_ratio: ratio,
                    statistic,
                    quasi_dispersion,
                    p,
                })
            });
        let converged = estimate.is_some();
        rows.push(RowResult {
            feature,
            dispersion,
            estimate,
            failure,
            denominator_df: match method {
                NbTest::Lrt => None,
                NbTest::QuasiLikelihood => df.map(|df| df + PRIOR_DF),
                NbTest::ModeratedQl => df.filter(|_| converged),
            },
            adjusted: 1.0,
        });
    }

    if method == NbTest::ModeratedQl {
        moderation::apply(&mut rows, &abundances)?;
    }
    if options.nb_donor_guard {
        for row in &mut rows {
            if let Some(estimate) = &mut row.estimate {
                counts.fill(row.feature, &mut response)?;
                if donor_sensitive(
                    &design,
                    &mut response,
                    &pairs,
                    row.dispersion,
                    estimate.log2_change,
                ) {
                    row.failure = "donor-sensitive";
                    estimate.p = 1.0;
                }
            }
        }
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
    let gate = if calibrating {
        let summary = calibration::Summary::new(comparison, options, &rows)?;
        if options.nb_null_summary {
            writeln!(
                writer,
                "{}",
                serde_json::to_string(&summary)
                    .map_err(|e| invalid(format!("cannot serialize null summary: {e}")))?
            )?;
            return Ok(());
        }
        Some(summary.gate(options)?)
    } else {
        None
    };
    let count_failures = |status: &str| {
        rows.iter()
            .filter(|row| row.estimate.is_none() && row.failure == status)
            .count()
    };
    let boundary = count_failures("boundary-all-zero-condition");
    let nonestimable = count_failures("nonestimable-contrast");
    let nonconverged = count_failures("nonconverged");
    let method_name = match method {
        NbTest::ModeratedQl if options.nb_donor_guard => "moderated-ql-guarded",
        NbTest::ModeratedQl => "moderated-ql",
        NbTest::Lrt => "lrt",
        NbTest::QuasiLikelihood => "quasi-likelihood",
    };
    let alternative = match options.nb_alternative {
        NbAlternative::TwoSided => "two-sided",
        NbAlternative::Greater => "greater",
        NbAlternative::Less => "less",
    };
    eprintln!(
        "Negative binomial GLM used {method_name} ({alternative}) for {} features. Boundary fits: {boundary}. Nonestimable contrasts: {nonestimable}. Nonconverged fits: {nonconverged}. Full residual degrees of freedom: {global_df}. Features fit after removing zero donor pairs: {reduced}.",
        rows.len()
    );
    if options.dispersion.is_none() || method == NbTest::QuasiLikelihood {
        eprintln!(
            "Experimental dispersion or quasi-likelihood inference. Calibrate error rates on assay-matched replicates before drawing biological conclusions."
        );
    }
    // A saved table must identify the tested tail even without the CLI log.
    let method_name = match options.nb_alternative {
        NbAlternative::TwoSided if gate.is_some() => format!("{method_name}-gated"),
        NbAlternative::TwoSided => method_name.to_owned(),
        _ => format!("{method_name}-{alternative}"),
    };
    let extra_header = if gate.is_some() {
        "\tbh_q_value\tcohort_p_value"
    } else {
        ""
    };
    writeln!(
        writer,
        "feature_id\tlog2_rate_ratio\tdispersion\tlikelihood_ratio\tp_value\tq_value\tfit_status\tnb_test\ttest_statistic\tquasi_dispersion\tdenominator_df{extra_header}"
    )?;
    for row in rows {
        let id = &comparison.matrix.features()[row.feature].id;
        let test_df = row
            .denominator_df
            .map_or_else(|| "NA".to_owned(), |df| df.to_string());
        let extra = match gate {
            Some(p) if row.estimate.is_some() => format!("\t{}\t{p}", row.adjusted),
            Some(p) => format!("\tNA\t{p}"),
            None => String::new(),
        };
        if let Some(estimate) = row.estimate {
            let status = if row.failure == "donor-sensitive" {
                row.failure
            } else {
                "converged"
            };
            let quasi = estimate
                .quasi_dispersion
                .map_or_else(|| "NA".to_owned(), |x| x.to_string());
            writeln!(
                writer,
                "{id}\t{}\t{}\t{}\t{}\t{}\t{status}\t{method_name}\t{}\t{quasi}\t{test_df}{extra}",
                estimate.log2_change,
                row.dispersion,
                estimate.likelihood_ratio,
                estimate.p,
                row.adjusted.max(gate.unwrap_or(0.0)),
                estimate.statistic
            )?;
        } else {
            let status = row.failure;
            writeln!(
                writer,
                "{id}\tNA\t{}\tNA\tNA\tNA\t{status}\t{method_name}\tNA\tNA\t{test_df}{extra}",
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
    #[test]
    fn donor_omission_preserves_the_response_and_rejects_single_donor_effects() {
        let pairs = [[0, 4], [1, 5], [2, 6], [3, 7]];
        let null: Vec<Vec<f64>> = (0..8)
            .map(|i| (0..4).map(|j| f64::from(i % 4 == j)).collect())
            .collect();
        let full = null
            .iter()
            .enumerate()
            .map(|(i, row)| {
                let mut x = row.clone();
                x.push(f64::from(i >= 4));
                x
            })
            .collect();
        let design = ModelDesign {
            null,
            full,
            offsets: vec![0.0; 8],
        };
        for (mut y, expected) in [
            ([10., 10., 10., 10., 20., 20., 20., 20.], false),
            ([10., 10., 10., 10., 10., 10., 10., 50.], true),
            ([10., 10., 10., 10., 0., 0., 0., 80.], true),
            ([10., 10., 10., 10., 9., 9., 9., 53.], true),
        ] {
            let original = y;
            assert_eq!(donor_sensitive(&design, &mut y, &pairs, 0.1, 1.0), expected);
            assert_eq!(original, y);
        }
        let mut offset_design = design;
        offset_design.offsets = (1..=8).map(|x| (x as f64).ln()).collect();
        for mut y in [
            [0., 9., 3., 7., 0., 12., 2., 6.],
            [1., 4., 3., 1., 15., 20., 25., 23.],
            [3., 0., 2., 8., 0., 0., 0., 8.],
        ] {
            for effect in [-1.2, 0.4, 2.5] {
                let fast = profile_sensitive(&offset_design, &y, &pairs, 0.2, effect);
                let slow = refit_sensitive(&offset_design, &mut y, &pairs, 0.2, effect);
                assert_eq!(fast, Some(slow));
            }
        }
    }
}
