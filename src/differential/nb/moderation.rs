//! Empirical Bayes moderation of residual scale within abundance strata.
//! Estimation uses residuals only, never the contrast statistic or its sign.
use super::{RowResult, f_distribution, invalid};
use crate::Result;

const MIN_FEATURES: usize = 24;

#[derive(Clone, Copy)]
struct Moment {
    index: usize,
    df: f64,
    scale: f64,
}

fn moderate_group(group: &mut [Moment], rows: &mut [RowResult]) {
    group.sort_unstable_by(|a, b| a.scale.total_cmp(&b.scale).then(a.df.total_cmp(&b.df)));
    let q1 = group[group.len() / 4].scale;
    let q3 = group[group.len() * 3 / 4].scale;
    let fence = (q3 + 3.0 * (q3 - q1)).max(1.0);
    let clipped = |x: &Moment| x.scale.min(fence);
    let second = |x: &Moment| clipped(x).powi(2) / (1.0 + 2.0 / x.df);
    let sum = group.iter().map(clipped).sum::<f64>();
    let squares = group.iter().map(second).sum::<f64>();
    let total_df = group.iter().map(|x| x.df).sum::<f64>();
    let n = (group.len() - 1) as f64;
    for x in group {
        let row = &mut rows[x.index];
        let fit = row.estimate.as_mut().expect("converged feature");
        // Under D/d | Q ~ Q * chi-square(d)/d, the second moment
        // divided by 1+2/d estimates E[Q^2]. Exclude the tested feature.
        let mean = ((sum - clipped(x)) / n).max(0.0);
        let m2 = (squares - second(x)) / n;
        let variance = m2 - mean * mean;
        // For a scaled inverse chi-square, CV^2 = 2/(nu-4).
        // Do not borrow more information than the other residuals contain.
        let pool = total_df - x.df;
        let prior_df = if x.scale > fence {
            0.0
        } else if variance <= 0.0 {
            pool
        } else {
            (4.0 + 2.0 * mean * mean / variance).min(pool)
        };
        let prior_sum = (prior_df - 2.0).max(0.0) * mean;
        let df = x.df + prior_df;
        let posterior = ((x.df * x.scale + prior_sum) / df).max(1.0);
        fit.quasi_dispersion = Some(posterior);
        fit.statistic = fit.likelihood_ratio / posterior;
        fit.p = f_distribution::upper_tail(fit.statistic, df);
        row.denominator_df = Some(df);
    }
}

pub(super) fn apply(rows: &mut [RowResult], abundances: &[f64]) -> Result<()> {
    let mut valid = Vec::new();
    for (index, row) in rows.iter().enumerate() {
        if let Some(fit) = &row.estimate {
            let df = row.denominator_df.expect("residual degrees of freedom");
            if df <= 0.0 {
                return Err(invalid(
                    "moderated QL needs positive residual degrees of freedom",
                ));
            }
            valid.push(Moment {
                index,
                df,
                scale: fit.quasi_dispersion.expect("residual scale"),
            });
        }
    }
    if valid.len() < MIN_FEATURES {
        return Err(invalid(
            "moderated QL requires at least 24 converged features",
        ));
    }
    valid.sort_unstable_by(|a, b| abundances[a.index].total_cmp(&abundances[b.index]));
    let bins = (valid.len() / 48).clamp(1, 10);
    let mut start = 0;
    for i in 1..=bins {
        let mut end = valid.len() * i / bins;
        if end <= start {
            continue;
        }
        while end < valid.len() && abundances[valid[end - 1].index] == abundances[valid[end].index]
        {
            end += 1;
        }
        if end - start < MIN_FEATURES || valid.len() - end < MIN_FEATURES && end != valid.len() {
            continue;
        }
        moderate_group(&mut valid[start..end], rows);
        start = end;
    }
    debug_assert_eq!(start, valid.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::super::Estimate;
    use super::*;

    fn row(i: usize, scale: f64, df: f64) -> RowResult {
        RowResult {
            feature: i,
            dispersion: 0.1,
            estimate: Some(Estimate {
                log2_change: 1.0,
                likelihood_ratio: 12.0,
                statistic: 0.0,
                quasi_dispersion: Some(scale),
                p: 1.0,
            }),
            failure: "nonconverged",
            denominator_df: Some(df),
            adjusted: 1.0,
        }
    }

    #[test]
    fn outlier_is_not_shrunk_or_allowed_to_inflate_its_neighbors() {
        let mut rows: Vec<_> = (0..48).map(|i| row(i, 1.0, 5.0)).collect();
        rows[0] = row(0, 100.0, 4.0);
        rows[1] = row(1, 1.0, 3.0);
        apply(&mut rows, &[1.0; 48]).unwrap();
        assert_eq!(rows[0].denominator_df, Some(4.0));
        let outlier = rows[0].estimate.as_ref().unwrap();
        assert_eq!(outlier.statistic, 0.12);
        assert!(outlier.p > 0.7);
        assert_eq!(rows[1].denominator_df, Some(237.0));
        let regular = rows[1].estimate.as_ref().unwrap();
        assert_eq!(regular.statistic, 12.0);
        assert!(regular.p < 0.001);
    }

    #[test]
    fn empirical_second_moment_excludes_the_tested_scale() {
        let mut rows: Vec<_> = (0..25)
            .map(|i| row(i, if i < 12 { 1.0 } else { 3.0 }, 10.0))
            .collect();
        rows[24] = row(24, 2.0, 6.0);
        apply(&mut rows, &[1.0; 25]).unwrap();
        // Mean 2, second moment 5 / 1.2, variance 1/6, prior df 52.
        let fit = rows[24].estimate.as_ref().unwrap();
        assert!((rows[24].denominator_df.unwrap() - 58.0).abs() < 1e-10);
        assert!((fit.quasi_dispersion.unwrap() - 112.0 / 58.0).abs() < 1e-10);
        let mut too_few: Vec<_> = (0..23).map(|i| row(i, 1.0, 4.0)).collect();
        assert!(apply(&mut too_few, &[1.0; 23]).is_err());
    }
}
