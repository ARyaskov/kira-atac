//! Exploratory one-dimensional Otsu split on log10 peak counts.
use super::CellQc;
use crate::{Error, Result};
use std::collections::BTreeMap;

#[derive(serde::Serialize)]
pub(super) struct Split {
    pub minimum: u64,
    fitted: usize,
    low_mean_log10: f64,
    high_mean_log10: f64,
}

pub(super) fn fit(cells: &[CellQc]) -> Result<Split> {
    let mut counts = BTreeMap::<u64, usize>::new();
    for count in cells
        .iter()
        .filter_map(|c| c.fragments_in_peaks)
        .filter(|&k| k >= 10)
    {
        *counts.entry(count).or_default() += 1;
    }
    let fitted: usize = counts.values().sum();
    let total: f64 = counts
        .iter()
        .map(|(&k, &n)| (k as f64).log10() * n as f64)
        .sum();
    let (mut left, mut sum) = (0, 0.0);
    let mut best = None;
    for (&k, &n) in &counts {
        left += n;
        sum += (k as f64).log10() * n as f64;
        let right = fitted - left;
        if left.min(right) < 20 {
            continue;
        }
        let low = sum / left as f64;
        let high = (total - sum) / right as f64;
        let score = left as f64 * right as f64 * (high - low).powi(2);
        if best.is_none_or(|(old, _, _)| score > old) {
            best = Some((score, low, high));
        }
    }
    let ambiguous = || {
        Error::Invalid(
            "no supported peak-count split; use an external barcode list or empirical controls"
                .into(),
        )
    };
    let (_, low, high) = best.ok_or_else(ambiguous)?;
    // Avoid advancing an integral geometric midpoint by one due to rounding.
    let midpoint = 10f64.powf((low + high) / 2.0);
    let minimum = (midpoint * (1.0 - 1e-12)).ceil().max(100.0) as u64;
    if high - low < 1.0 - 1e-12 || counts.range(minimum..).map(|(_, n)| n).sum::<usize>() < 20 {
        return Err(ambiguous());
    }
    Ok(Split {
        minimum,
        fitted,
        low_mean_log10: low,
        high_mean_log10: high,
    })
}
