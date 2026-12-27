//! Library exposures fitted without condition labels.

use std::{collections::HashSet, io::BufRead, path::Path};

use clap::ValueEnum;

use crate::{Error, Result, fragment::buffered_input, matrix::AccessibilityMatrix};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, ValueEnum)]
pub enum Normalization {
    /// Sum of counts over the normalization features.
    #[default]
    TotalCount,
    /// Weighted trimmed mean of M-values.
    Tmm,
    /// Median ratios with a positive-count geometric mean.
    MedianRatio,
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

type Count = (u32, f64);

pub(super) fn effective_library_sizes(
    matrix: &AccessibilityMatrix,
    columns: &[usize],
    normalization: Normalization,
    feature_path: Option<&Path>,
) -> Result<Vec<f64>> {
    let keep = feature_path
        .map(|path| {
            let mut ids = HashSet::new();
            for line in buffered_input(std::fs::File::open(path)?)?.lines() {
                let id = line?;
                if id.is_empty() || !ids.insert(id) {
                    return Err(invalid("empty or repeated normalization feature ID"));
                }
            }
            let mask: Vec<_> = matrix
                .features()
                .iter()
                .map(|feature| ids.remove(&feature.id))
                .collect();
            if let Some(missing) = ids.into_iter().min() {
                return Err(invalid(format!("unknown normalization feature {missing}")));
            }
            if !mask.contains(&true) {
                return Err(invalid("no normalization features supplied"));
            }
            Ok(mask)
        })
        .transpose()?;
    let mut totals = Vec::with_capacity(columns.len());
    let mut nonempty = HashSet::new();
    let mut retained = Vec::with_capacity(columns.len());
    for &column in columns {
        let (indices, values) = matrix.view().segment(column).expect("selected column");
        let mut total = 0u128;
        let mut sample = Vec::new();
        for (&row, &value) in indices.iter().zip(values) {
            if keep.as_ref().is_some_and(|keep| !keep[row as usize]) {
                continue;
            }
            total += u128::from(value);
            if normalization != Normalization::TotalCount {
                sample.push((row, value as f64));
                nonempty.insert(row);
            }
        }
        if total == 0 {
            return Err(invalid(format!(
                "sample {} has zero count across the normalization features",
                matrix.barcodes()[column]
            )));
        }
        totals.push(total as f64);
        if normalization != Normalization::TotalCount {
            retained.push(sample);
        }
    }
    match normalization {
        Normalization::TotalCount => Ok(totals),
        Normalization::MedianRatio => median_ratios(&retained, &totals, matrix.features().len()),
        Normalization::Tmm => tmm(&retained, &totals, nonempty.len()),
    }
}

fn median(mut values: Vec<f64>) -> Option<f64> {
    values.sort_unstable_by(f64::total_cmp);
    let middle = values.len() / 2;
    let high = *values.get(middle)?;
    Some(if values.len().is_multiple_of(2) {
        0.5 * (high + values[middle - 1])
    } else {
        high
    })
}

fn log_geometric_mean(values: &[f64]) -> f64 {
    values.iter().map(|x| x.ln()).sum::<f64>() / values.len() as f64
}

fn median_ratios(samples: &[Vec<Count>], totals: &[f64], rows: usize) -> Result<Vec<f64>> {
    let n = samples.len() as f64;
    // Calculate the nth root of the product of positive counts for every peak.
    let mut log_reference = vec![0.0; rows];
    for sample in samples {
        for &(row, count) in sample {
            log_reference[row as usize] += count.ln() / n;
        }
    }
    let log_ratios = samples
        .iter()
        .map(|sample| {
            let ratios = sample
                .iter()
                .map(|&(row, count)| count.ln() - log_reference[row as usize])
                .collect();
            median(ratios).ok_or_else(|| invalid("sample has no positive median ratios"))
        })
        .collect::<Result<Vec<_>>>()?;
    let center = log_ratios.iter().sum::<f64>() / n;
    let log_scale = log_geometric_mean(totals);
    Ok(log_ratios
        .into_iter()
        .map(|ratio| (log_scale + ratio - center).exp())
        .collect())
}

/// The type-7 upper quartile includes implicit zeros over nonempty features.
fn upper_quartile(sample: &[Count], nrows: usize) -> f64 {
    let mut counts: Vec<_> = sample.iter().map(|&(_, count)| count).collect();
    counts.sort_unstable_by(f64::total_cmp);
    let zeros = nrows - counts.len();
    let value = |index| {
        if index < zeros {
            0.0
        } else {
            counts[index - zeros]
        }
    };
    let h = (nrows - 1) as f64 * 0.75;
    value(h.floor() as usize) + h.fract() * (value(h.ceil() as usize) - value(h.floor() as usize))
}

fn tmm(samples: &[Vec<Count>], totals: &[f64], nrows: usize) -> Result<Vec<f64>> {
    let quartiles: Vec<_> = samples
        .iter()
        .zip(totals)
        .map(|(sample, total)| upper_quartile(sample, nrows) / total)
        .collect();
    let mean = quartiles.iter().sum::<f64>() / quartiles.len() as f64;
    let reference = if median(quartiles.clone()).expect("samples supplied") < 1e-20 {
        let abundance: Vec<_> = samples
            .iter()
            .map(|sample| sample.iter().map(|&(_, count)| count.sqrt()).sum::<f64>())
            .collect();
        (0..samples.len())
            .max_by(|&left, &right| {
                abundance[left]
                    .total_cmp(&abundance[right])
                    .then(right.cmp(&left))
            })
            .expect("samples supplied")
    } else {
        (0..samples.len())
            .min_by(|&left, &right| {
                (quartiles[left] - mean)
                    .abs()
                    .total_cmp(&(quartiles[right] - mean).abs())
            })
            .expect("samples supplied")
    };
    let log_factors = samples
        .iter()
        .zip(totals)
        .enumerate()
        .map(|(index, (sample, &total))| {
            if index == reference {
                Ok(0.0)
            } else {
                trimmed_log_ratio(sample, total, &samples[reference], totals[reference])
                    .ok_or_else(|| invalid("TMM has no usable shared peaks after trimming"))
            }
        })
        .collect::<Result<Vec<_>>>()?;
    let center = log_factors.iter().sum::<f64>() / samples.len() as f64;
    Ok(totals
        .iter()
        .zip(log_factors)
        .map(|(&total, log_factor)| total * (log_factor - center).exp())
        .collect())
}

/// Keep fractional average ranks inside the inclusive trimming bounds.
fn trim(values: &[[f64; 3]], field: usize, fraction: f64, keep: &mut [bool]) {
    let mut order: Vec<_> = (0..values.len()).collect();
    order.sort_unstable_by(|&left, &right| values[left][field].total_cmp(&values[right][field]));
    let low = (values.len() as f64 * fraction).floor() as usize;
    let high = values.len() - low;
    let mut start = 0;
    while start < order.len() {
        let value = values[order[start]][field];
        let end = start + order[start..].partition_point(|&index| values[index][field] == value);
        let rank = 0.5 * ((start + 1) as f64 + end as f64);
        for &index in &order[start..end] {
            keep[index] &= rank >= (low + 1) as f64 && rank <= high as f64;
        }
        start = end;
    }
}

fn trimmed_log_ratio(
    sample: &[Count],
    sample_total: f64,
    reference: &[Count],
    reference_total: f64,
) -> Option<f64> {
    let mut values = Vec::new();
    let mut r = 0;
    for &(row, count) in sample {
        r += reference[r..].partition_point(|&(other, _)| other < row);
        let Some(&(other, baseline)) = reference.get(r) else {
            break;
        };
        if other != row {
            continue;
        }
        let scaled = count / sample_total;
        let base = baseline / reference_total;
        let variance = (1.0 - scaled) / count + (1.0 - base) / baseline;
        let weight = if variance > 0.0 {
            variance.recip()
        } else {
            1.0
        };
        values.push([
            (scaled / base).ln(),
            0.5 * (scaled.ln() + base.ln()),
            weight,
        ]);
    }
    let mut keep = vec![true; values.len()];
    trim(&values, 0, 0.30, &mut keep);
    trim(&values, 1, 0.05, &mut keep);
    let (sum, weights) = values
        .into_iter()
        .zip(keep)
        .filter_map(|([ratio, _, weight], keep)| keep.then_some((ratio * weight, weight)))
        .fold((0.0, 0.0), |(s, w), (x, v)| (s + x, w + v));
    (weights > 0.0).then(|| sum / weights)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn positive_count_median_ratios_handle_peaks_with_zeros() {
        let samples = vec![vec![(0, 4.0), (1, 2.0)], vec![(0, 16.0), (2, 8.0)]];
        let exposures = median_ratios(&samples, &[6.0, 24.0], 3).unwrap();
        // Feature 0 geometric mean is 8. Rows 1 and 2 use square roots of 2 and 8.
        // The positive ratios in sample A are 0.5 and sqrt(2), and in B are
        // 2 and sqrt(8). The specimen medians are calculated on the log scale.
        let ratio = (2.0_f64 * 8.0_f64.sqrt() / (0.5 * 2.0_f64.sqrt())).sqrt();
        assert!((exposures[1] / exposures[0] - ratio).abs() < 1e-12);
        assert!((exposures[0] * exposures[1] - 144.0).abs() < 1e-10);
    }

    #[test]
    fn tmm_trims_outlier_using_shared_peak_ranks() {
        let reference: Vec<_> = (1..=10).map(|row| (row, f64::from(row))).collect();
        let mut sample: Vec<_> = reference
            .iter()
            .map(|&(row, count)| (row, 2.0 * count))
            .collect();
        sample[9].1 = 990.0;
        let log = trimmed_log_ratio(&sample, 1080.0, &reference, 55.0).unwrap();
        let expected = (2.0_f64 * 55.0 / 1080.0).ln();
        assert!((log - expected).abs() < 1e-12);
    }
}
