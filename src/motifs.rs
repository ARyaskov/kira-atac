//! Overrepresentation of supplied motif occurrences in selected genomic peaks.

use std::collections::{HashMap, HashSet};

use crate::{Error, Result, matrix::valid_label};

mod matching;

pub use matching::{Matching, MotifAnalysis, analyze};

/// One observed presence of a motif in one peak.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct MotifOccurrence {
    pub peak_id: String,
    pub motif_id: String,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MotifEnrichment {
    pub motif_id: String,
    pub background_peaks: usize,
    pub selected_peaks: usize,
    pub background_with_motif: usize,
    pub selected_with_motif: usize,
    pub p_value: f64,
    pub q_value: f64,
}

/// Test overrepresentation under uniform sampling without replacement from
/// the stated background, which includes the selected peaks.
///
/// Each peak contributes one binary presence observation per motif. Every
/// motif named in the occurrence table participates in the Benjamini-Hochberg
/// adjustment, including motifs absent from the selection. Rows are returned
/// in motif identifier order. This test assumes that peaks are exchangeable
/// under the null. It does not account for differences in peak length, GC
/// content, or accessibility between selected and background peaks.
pub fn motif_enrichment(
    background_peaks: &[String],
    selected_peaks: &[String],
    occurrences: &[MotifOccurrence],
) -> Result<Vec<MotifEnrichment>> {
    motif_enrichment_in_universe(background_peaks, selected_peaks, occurrences, None)
}

/// Test every motif in an explicitly declared panel, including zero-hit motifs.
pub fn motif_enrichment_in_universe(
    background_peaks: &[String],
    selected_peaks: &[String],
    occurrences: &[MotifOccurrence],
    motif_universe: Option<&[String]>,
) -> Result<Vec<MotifEnrichment>> {
    let (background, selected) = validated_universe(background_peaks, selected_peaks)?;
    validate_occurrences(&background, occurrences)?;
    let mut counts: HashMap<_, _> = motif_ids(occurrences, motif_universe)?
        .into_iter()
        .map(|id| (id, (0, 0)))
        .collect();
    for occurrence in occurrences {
        let peak = occurrence.peak_id.as_str();
        let (background_hits, selected_hits) = counts
            .get_mut(occurrence.motif_id.as_str())
            .expect("motif belongs to the validated universe");
        *background_hits += 1;
        *selected_hits += usize::from(selected.contains(peak));
    }

    let mut result: Vec<_> = counts
        .into_iter()
        .map(
            |(motif, (background_hits, selected_hits))| MotifEnrichment {
                motif_id: motif.to_owned(),
                background_peaks: background.len(),
                selected_peaks: selected.len(),
                background_with_motif: background_hits,
                selected_with_motif: selected_hits,
                p_value: hypergeometric_upper_tail(
                    background.len(),
                    background_hits,
                    selected.len(),
                    selected_hits,
                ),
                q_value: 1.0,
            },
        )
        .collect();
    adjust_bh(&mut result);
    Ok(result)
}

fn validated_universe<'a>(
    background_peaks: &'a [String],
    selected_peaks: &'a [String],
) -> Result<(HashSet<&'a str>, HashSet<&'a str>)> {
    if background_peaks.is_empty() {
        return Err(Error::Invalid("motif background is empty".into()));
    }
    let background = peak_ids(background_peaks, "background")?;
    let selected = peak_ids(selected_peaks, "selection")?;
    for peak in selected_peaks {
        if !background.contains(peak.as_str()) {
            return Err(Error::Invalid(format!(
                "selected peak is outside the motif background: {peak}"
            )));
        }
    }

    Ok((background, selected))
}

fn motif_ids<'a>(
    occurrences: &'a [MotifOccurrence],
    universe: Option<&'a [String]>,
) -> Result<Vec<&'a str>> {
    let mut ids = if let Some(panel) = universe {
        if panel.is_empty() {
            return Err(Error::Invalid("motif panel is empty".into()));
        }
        let mut ids = HashSet::new();
        for id in panel {
            if !valid_label(id) || !ids.insert(id.as_str()) {
                return Err(Error::Invalid(format!(
                    "invalid or duplicate motif panel ID: {id}"
                )));
            }
        }
        for occurrence in occurrences {
            if !ids.contains(occurrence.motif_id.as_str()) {
                return Err(Error::Invalid(format!(
                    "occurrence motif is outside the panel: {}",
                    occurrence.motif_id
                )));
            }
        }
        ids.into_iter().collect::<Vec<_>>()
    } else {
        occurrences.iter().map(|x| x.motif_id.as_str()).collect()
    };
    ids.sort_unstable();
    ids.dedup();
    Ok(ids)
}

fn validate_occurrences(background: &HashSet<&str>, occurrences: &[MotifOccurrence]) -> Result<()> {
    let mut pairs = HashSet::new();
    for occurrence in occurrences {
        let peak = occurrence.peak_id.as_str();
        let motif = occurrence.motif_id.as_str();
        if !valid_label(motif) {
            return Err(Error::Invalid("invalid motif occurrence identifier".into()));
        }
        if !background.contains(peak) {
            return Err(Error::Invalid(format!(
                "motif occurrence peak is outside the background: {peak}"
            )));
        }
        if !pairs.insert((peak, motif)) {
            return Err(Error::Invalid(format!(
                "duplicate motif occurrence for {peak} and {motif}"
            )));
        }
    }
    Ok(())
}

fn adjust_bh(result: &mut [MotifEnrichment]) {
    let hypotheses = result.len() as f64;
    result.sort_unstable_by(|left, right| {
        left.p_value
            .total_cmp(&right.p_value)
            .then_with(|| left.motif_id.cmp(&right.motif_id))
    });
    let mut adjusted = 1.0_f64;
    for (rank, row) in result.iter_mut().enumerate().rev() {
        adjusted = adjusted.min(row.p_value * hypotheses / (rank + 1) as f64);
        row.q_value = adjusted;
    }
    result.sort_unstable_by(|left, right| left.motif_id.cmp(&right.motif_id));
}

fn peak_ids<'a>(peaks: &'a [String], group: &str) -> Result<HashSet<&'a str>> {
    let mut ids = HashSet::with_capacity(peaks.len());
    for peak in peaks {
        if !valid_label(peak) {
            return Err(Error::Invalid(format!(
                "invalid peak identifier in motif {group}"
            )));
        }
        if !ids.insert(peak.as_str()) {
            return Err(Error::Invalid(format!(
                "duplicate peak in motif {group}: {peak}"
            )));
        }
    }
    Ok(ids)
}

#[derive(Default)]
struct ProbabilityMass {
    sum: f64,
    compensation: f64,
}

impl ProbabilityMass {
    fn add(&mut self, value: f64) {
        let adjusted = value - self.compensation;
        let next = self.sum + adjusted;
        self.compensation = (next - self.sum) - adjusted;
        self.sum = next;
    }
}

/// Evaluate the exact discrete model using mode-centered adjacent PMF ratios.
/// Relative weights peak at one, avoiding huge binomial coefficients and
/// subtraction of a near-one CDF. Tails below the normal f64 range are
/// rounded up to f64::MIN_POSITIVE.
fn hypergeometric_upper_tail(population: usize, hits: usize, draws: usize, observed: usize) -> f64 {
    let misses = population - hits;
    let lower = draws.saturating_sub(misses);
    let upper = draws.min(hits);
    if observed <= lower {
        return 1.0;
    }
    let mode = (((draws as u128 + 1) * (hits as u128 + 1)) / (population as u128 + 2)) as usize;
    let mode = mode.clamp(lower, upper);
    let mut all = ProbabilityMass::default();
    let mut tail = ProbabilityMass::default();
    all.add(1.0);
    if mode >= observed {
        tail.add(1.0);
    }

    let mut weight = 1.0;
    for x in mode..upper {
        let numerator = (hits - x) as f64 * (draws - x) as f64;
        let denominator = (x + 1) as f64 * (misses - (draws - x) + 1) as f64;
        weight *= numerator / denominator;
        if weight == 0.0 {
            break;
        }
        all.add(weight);
        if x + 1 >= observed {
            tail.add(weight);
        }
    }

    let mut weight = 1.0;
    for x in (lower + 1..=mode).rev() {
        let numerator = x as f64 * (misses - (draws - x)) as f64;
        let denominator = (hits - x + 1) as f64 * (draws - x + 1) as f64;
        weight *= numerator / denominator;
        if weight == 0.0 {
            break;
        }
        all.add(weight);
        if x > observed {
            tail.add(weight);
        }
    }

    (tail.sum / all.sum).clamp(f64::MIN_POSITIVE, 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn combinations(n: usize, k: usize) -> u64 {
        if k > n {
            return 0;
        }
        (1..=k).fold(1, |value, step| value * (n + 1 - step) as u64 / step as u64)
    }

    #[test]
    fn hypergeometric_tail_matches_small_integer_oracle() {
        for population in 1_usize..=14 {
            for hits in 0..=population {
                for draws in 0..=population {
                    let misses = population - hits;
                    let lower = draws.saturating_sub(misses);
                    let upper = hits.min(draws);
                    for observed in lower..=upper {
                        let numerator: u64 = (observed..=upper)
                            .map(|x| combinations(hits, x) * combinations(misses, draws - x))
                            .sum();
                        let expected = numerator as f64 / combinations(population, draws) as f64;
                        let actual = hypergeometric_upper_tail(population, hits, draws, observed);
                        assert!(
                            (actual - expected).abs() < 1e-13,
                            "population={population} hits={hits} draws={draws} observed={observed}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn large_rare_tail_remains_representable() {
        // Independent Python integer-combination oracle for N=1,000,000.
        let expected = 1.123_707_739_296_206_3e-19;
        let actual = hypergeometric_upper_tail(1_000_000, 1_000, 1_000, 20);
        assert!((actual / expected - 1.0).abs() < 1e-13);
        assert_eq!(
            hypergeometric_upper_tail(1_000_000, 1_000, 1_000, 1_000),
            f64::MIN_POSITIVE
        );
    }

    #[test]
    fn bh_includes_motifs_with_no_selected_occurrences() -> Result<()> {
        let mut background: Vec<_> = (0..10).map(|id| format!("peak-{id}")).collect();
        let selected = background[..3].to_vec();
        let mut occurrences = Vec::new();
        for (motif, peak_indices) in [
            ("a", &[0, 1, 2, 3][..]),
            ("b", &[0, 1][..]),
            ("c", &[9][..]),
        ] {
            for &index in peak_indices {
                occurrences.push(MotifOccurrence {
                    motif_id: motif.into(),
                    peak_id: background[index].clone(),
                });
            }
        }
        let result = motif_enrichment(&background, &selected, &occurrences)?;
        let [a, b, c] = result.as_slice() else {
            panic!("expected three tested motifs");
        };
        assert_eq!(
            (&*a.motif_id, a.background_with_motif, a.selected_with_motif),
            ("a", 4, 3)
        );
        assert_eq!(
            (&*b.motif_id, b.background_with_motif, b.selected_with_motif),
            ("b", 2, 2)
        );
        assert_eq!(
            (&*c.motif_id, c.background_with_motif, c.selected_with_motif),
            ("c", 1, 0)
        );
        assert!((a.p_value - 4.0 / 120.0).abs() < 1e-14);
        assert!((b.p_value - 8.0 / 120.0).abs() < 1e-14);
        assert!((a.q_value - 0.1).abs() < 1e-14);
        assert!((b.q_value - 0.1).abs() < 1e-14);
        assert_eq!((c.p_value, c.q_value), (1.0, 1.0));
        background.reverse();
        occurrences.reverse();
        assert_eq!(
            motif_enrichment(&background, &selected, &occurrences)?,
            result
        );
        Ok(())
    }

    #[test]
    fn duplicate_and_unrecognized_identifiers_fail() {
        let background = ["peak-0".into(), "peak-1".into()];
        let occurrence = MotifOccurrence {
            peak_id: "peak-0".into(),
            motif_id: "motif".into(),
        };
        let selected = &background[..1];
        assert!(motif_enrichment(&[], selected, &[]).is_err());
        assert!(motif_enrichment(&background, &["outside".into()], &[]).is_err());
        assert!(motif_enrichment(&background, &["peak-0".into(), "peak-0".into()], &[]).is_err());
        assert!(motif_enrichment(&["peak-0".into(), "peak-0".into()], selected, &[]).is_err());
        assert!(
            motif_enrichment(
                &background,
                selected,
                &[occurrence.clone(), occurrence.clone()]
            )
            .is_err()
        );
        assert!(
            motif_enrichment(
                &background,
                selected,
                &[MotifOccurrence {
                    peak_id: "outside".into(),
                    ..occurrence
                }]
            )
            .is_err()
        );
    }
}
