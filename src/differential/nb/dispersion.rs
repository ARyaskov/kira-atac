//! Design-aware feature dispersion estimates and abundance moderation.

use super::{MIN_DISPERSION, ModelDesign, fisher_cholesky, fit};

/// Correct the Poisson Pearson moment using the residual leverage weights.
/// In the linearized fit, E[X²] = sum_i (1-h_i)(1 + alpha * mu_i).
pub(super) fn pearson(design: &ModelDesign, y: &[f64]) -> Option<f64> {
    let fitted = fit(&design.full, y, &design.offsets, 0.0)?;
    let lower = fisher_cholesky(&design.full, &fitted.means)?;
    let mut transformed = vec![0.0; lower.len()];
    let mut weight = 0.0;
    let mut residual = 0.0;
    for ((row, &mean), &observed) in design.full.iter().zip(&fitted.means).zip(y) {
        for (i, factor) in lower.iter().enumerate() {
            let projection = factor[..i]
                .iter()
                .zip(&transformed[..i])
                .map(|(a, b)| a * b)
                .sum::<f64>();
            transformed[i] = (row[i] - projection) / factor[i];
        }
        let leverage = mean * transformed.iter().map(|v| v * v).sum::<f64>();
        weight += (1.0 - leverage.clamp(0.0, 1.0)) * mean;
        residual += (observed - mean).powi(2) / mean;
    }
    let estimate = (residual - design.residual_df() as f64) / weight;
    estimate.is_finite().then(|| estimate.max(MIN_DISPERSION))
}

/// Stirling remainder of log Gamma, recurred to an argument of at least 8.
fn stirling_remainder(mut x: f64) -> f64 {
    let mut remainder = 0.0;
    while x < 8.0 {
        remainder += (x + 0.5) * (1.0 / x).ln_1p() - 1.0;
        x += 1.0;
    }
    let t = 1.0 / (x * x);
    remainder
        + (1.0 / 12.0 + t * (-1.0 / 360.0 + t * (1.0 / 1260.0 + t * (-1.0 / 1680.0 + t / 1188.0))))
            / x
}

/// Cox-Reid profile, up to the constant Poisson saturated likelihood.
fn adjusted_profile(design: &ModelDesign, y: &[f64], log_dispersion: f64) -> f64 {
    let alpha = log_dispersion.exp();
    let size = alpha.recip();
    let Some(fitted) = fit(&design.full, y, &design.offsets, alpha) else {
        return f64::NEG_INFINITY;
    };
    let weights: Vec<_> = fitted
        .means
        .iter()
        .map(|&mu| mu / (1.0 + alpha * mu))
        .collect();
    let Some(lower) = fisher_cholesky(&design.full, &weights) else {
        return f64::NEG_INFINITY;
    };
    // Half the log determinant is the sum of log Cholesky diagonals.
    let information = lower
        .iter()
        .enumerate()
        .map(|(i, row)| row[i].ln())
        .sum::<f64>();
    let baseline = stirling_remainder(size);
    let saturated = y
        .iter()
        .map(|&count| -0.5 * (count / size).ln_1p() + stirling_remainder(size + count) - baseline)
        .sum::<f64>();
    saturated - 0.5 * fitted.deviance - information
}

/// Bounded profile maximization with a coarse grid and local golden search.
pub(super) fn cox_reid(design: &ModelDesign, y: &[f64]) -> Option<f64> {
    let log_min = MIN_DISPERSION.ln();
    let log_max = 100.0_f64.ln();
    let intervals = 12;
    let width = (log_max - log_min) / f64::from(intervals);
    let at = |index| log_min + f64::from(index) * width;
    let (best, value) = (0..=intervals)
        .map(|index| (index, adjusted_profile(design, y, at(index))))
        .max_by(|(_, a), (_, b)| a.total_cmp(b))?;
    if !value.is_finite() {
        return None;
    }
    let mut left = at((best - 1).max(0));
    let mut right = at((best + 1).min(intervals));
    let golden_ratio = 0.618_033_988_749_894_9;
    let mut a = right - golden_ratio * (right - left);
    let mut b = left + golden_ratio * (right - left);
    let mut fa = adjusted_profile(design, y, a);
    let mut fb = adjusted_profile(design, y, b);
    for _ in 0..24 {
        if fa < fb {
            left = a;
            a = b;
            fa = fb;
            b = left + golden_ratio * (right - left);
            fb = adjusted_profile(design, y, b);
        } else {
            right = b;
            b = a;
            fb = fa;
            a = right - golden_ratio * (right - left);
            fa = adjusted_profile(design, y, a);
        }
    }
    [(at(best), value), (a, fa), (b, fb)]
        .into_iter()
        .max_by(|(_, a), (_, b)| a.total_cmp(b))
        .map(|(x, _)| x.exp().max(MIN_DISPERSION))
}

fn median(values: &mut [f64]) -> f64 {
    values.sort_unstable_by(f64::total_cmp);
    (values[values.len() / 2] + values[(values.len() - 1) / 2]) * 0.5
}

/// Interpolate the bin medians on the log abundance and log dispersion axes.
pub(super) fn trend(abundances: &[f64], estimates: &[Option<f64>]) -> Vec<f64> {
    let mut usable: Vec<_> = abundances
        .iter()
        .zip(estimates)
        .filter_map(|(&mean, &estimate)| estimate.map(|value| (mean, value.ln())))
        .collect();
    if usable.is_empty() {
        return vec![MIN_DISPERSION; abundances.len()];
    }
    usable.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let bins = (usable.len() / 24).clamp(1, 10);
    let mut knots = Vec::new();
    let mut start = 0;
    for bin in 0..bins {
        let mut end = (bin + 1) * usable.len() / bins;
        if end <= start {
            continue;
        }
        // Never assign equal abundance values to different trend knots.
        while end < usable.len() && usable[end - 1].0 == usable[end].0 {
            end += 1;
        }
        let group = &usable[start..end];
        let mean = group[group.len() / 2].0;
        let mut values: Vec<_> = group.iter().map(|(_, estimate)| *estimate).collect();
        let value = median(&mut values);
        knots.push((mean, value));
        start = end;
    }
    abundances
        .iter()
        .map(|&x| {
            let right = knots.partition_point(|&(knot, _)| knot < x);
            let log_dispersion = match right {
                0 => knots[0].1,
                i if i == knots.len() => knots[i - 1].1,
                i => {
                    let (a, ya) = knots[i - 1];
                    let (b, yb) = knots[i];
                    ya + (yb - ya) * (x - a) / (b - a)
                }
            };
            log_dispersion.exp()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tied_abundance_uses_one_pooled_knot_regardless_of_row_order() {
        let mut estimates: Vec<_> = (1..=50).map(|i| Some(f64::from(i))).collect();
        let first = trend(&[0.0; 50], &estimates);
        estimates.reverse();
        assert_eq!(first, trend(&[0.0; 50], &estimates));
        assert!(
            first
                .iter()
                .all(|&v| (v - (25.0_f64 * 26.0).sqrt()).abs() < 1e-10)
        );
    }

    #[test]
    fn dispersion_accounts_for_unbalanced_group_leverage() {
        let y = [
            50.0, 150.0, 1.0, 1.0, 2.0, 5.0, 10.0, 2.0, 4.0, 2.0, 3.0, 0.0,
        ];
        let design = ModelDesign {
            full: (0..y.len()).map(|i| vec![1.0, f64::from(i >= 2)]).collect(),
            null: vec![vec![1.0]; y.len()],
            offsets: vec![0.0; y.len()],
        };
        // Residual weights are 1/2 and 9/10 for the two groups.
        let expected = (194.0 / 3.0) / 127.0;
        assert!((pearson(&design, &y).unwrap() - expected).abs() < 1e-8);
        // R optimize on sum(dnbinom(..., log=TRUE)) minus half log det(X'WX).
        assert!((cox_reid(&design, &y).unwrap() - 0.486_013_066_854_462_5).abs() < 1e-5);
    }
}
