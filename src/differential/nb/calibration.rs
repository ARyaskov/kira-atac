//! Rank two cohort statistics against prespecified independent null cohorts.
//! The resampling unit is the complete cohort, including its estimated trend.
use super::{Comparison, DifferentialDesign, DispersionMethod, RowResult, invalid};
use crate::Result;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{
    collections::HashSet,
    fs::File,
    io::{BufRead, BufReader},
};

#[derive(Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
struct Contract {
    version: u8,
    pairs: usize,
    guarded: bool,
    min_total: u64,
    min_nonzero: usize,
    universe: String,
    strata: String,
    features: usize,
    exposure_column: String,
    assay: Option<String>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Summary {
    contract: Contract,
    donors: Vec<String>,
    counts: String,
    tested: usize,
    // Preserve exact rank ties even with a non-round-tripping JSON parser.
    simes: String,
    mean_log_p: String,
}

fn fingerprint(items: impl IntoIterator<Item = impl AsRef<[u8]>>) -> String {
    let mut hash = Sha256::new();
    for bytes in items {
        let bytes = bytes.as_ref();
        hash.update((bytes.len() as u64).to_le_bytes());
        hash.update(bytes);
    }
    crate::reference::finish(hash)
}

fn scores(rows: &[RowResult]) -> (f64, f64) {
    let mut simes = 1.0_f64;
    let mut logs = Vec::with_capacity(rows.len());
    for row in rows {
        simes = simes.min(row.adjusted);
        let p = row.estimate.as_ref().map_or(1.0, |e| e.p);
        logs.push(p.max(f64::MIN_POSITIVE).ln());
    }
    logs.sort_unstable_by(f64::total_cmp);
    (simes, logs.iter().sum::<f64>() / rows.len() as f64)
}

impl Summary {
    pub(super) fn new(
        comparison: &Comparison<'_>,
        options: &DifferentialDesign,
        rows: &[RowResult],
    ) -> Result<Self> {
        let matrix = comparison.matrix;
        if !options.paired
            || options.exposure_column.is_none()
            || options.nb_dispersion != DispersionMethod::Pearson
            || !options.covariate.is_empty()
            || comparison
                .rows
                .iter()
                .any(|r| r.batch != comparison.rows[0].batch)
        {
            return Err(invalid(
                "null calibration requires paired Pearson QL, explicit exposure and no additional covariate or batch effects",
            ));
        }
        // The same identifier can refer to different intervals in two assays.
        let mut features: Vec<_> = matrix.features().iter().collect();
        features.sort_unstable_by_key(|f| &f.id);
        let mut hash = Sha256::new();
        for feature in features {
            for name in [&feature.id, &feature.contig] {
                hash.update((name.len() as u64).to_le_bytes());
                hash.update(name.as_bytes());
            }
            hash.update(feature.start.to_le_bytes());
            hash.update(feature.end.to_le_bytes());
        }
        let universe = crate::reference::finish(hash);
        let assay = matrix
            .provenance
            .as_ref()
            .map(|p| {
                serde_json::to_vec(&(
                    p.counting,
                    p.weight_by_support,
                    &p.coordinate_state,
                    p.deduplication,
                    &p.reference,
                    &p.sizes_sha256,
                    &p.sequence_sha256,
                    p.pseudobulk,
                ))
                .map(|encoded| fingerprint([encoded]))
            })
            .transpose()
            .map_err(|e| invalid(format!("invalid assay metadata: {e}")))?;
        // Ignore sample labels and axis order when detecting duplicate counts.
        let mut columns = Vec::with_capacity(comparison.columns.len());
        for &column in &comparison.columns {
            let (indices, counts) = matrix.view().segment(column).expect("selected column");
            let mut entries: Vec<_> = indices
                .iter()
                .zip(counts)
                .map(|(&i, &n)| (matrix.features()[i as usize].id.as_str(), n))
                .collect();
            entries.sort_unstable();
            let mut hash = Sha256::new();
            for (id, n) in entries {
                hash.update((id.len() as u64).to_le_bytes());
                hash.update(id.as_bytes());
                hash.update(n.to_le_bytes());
            }
            columns.push(crate::reference::finish(hash));
        }
        columns.sort_unstable();
        let donors = comparison
            .rows
            .iter()
            .filter(|r| r.treated)
            .map(|r| fingerprint([r.donor]))
            .collect::<Vec<_>>();
        let (simes, mean_log_p) = scores(rows);
        Ok(Self {
            contract: Contract {
                version: 1,
                pairs: donors.len(),
                guarded: options.nb_donor_guard,
                min_total: options.min_total_count,
                min_nonzero: options.min_nonzero_samples,
                universe,
                strata: fingerprint(
                    comparison
                        .strata
                        .iter()
                        .flat_map(|(&key, &value)| [key, value]),
                ),
                features: matrix.features().len(),
                assay,
                exposure_column: options.exposure_column.clone().expect("validated exposure"),
            },
            donors,
            counts: fingerprint(columns),
            tested: rows.len(),
            simes: simes.to_string(),
            mean_log_p: mean_log_p.to_string(),
        })
    }

    fn values(&self) -> Result<(f64, f64)> {
        let value = |s: &str| s.parse::<f64>().map_err(|_| invalid("invalid null score"));
        let (s, l) = (value(&self.simes)?, value(&self.mean_log_p)?);
        let valid_hash = |s: &str| {
            s.len() == 64
                && s.bytes()
                    .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase())
        };
        if !(0.0..=1.0).contains(&s)
            || !(-709.0..=0.0).contains(&l)
            || self.tested < 24
            || self.tested > self.contract.features
            || self.donors.len() != self.contract.pairs
            || !valid_hash(&self.counts)
            || self.donors.iter().any(|x| !valid_hash(x))
        {
            return Err(invalid("invalid null cohort summary"));
        }
        Ok((s, l))
    }

    pub(super) fn gate(&self, options: &DifferentialDesign) -> Result<f64> {
        let (s, l) = self.values()?;
        let mut donors: HashSet<_> = self.donors.iter().cloned().collect();
        let mut inputs = HashSet::from([self.counts.clone()]);
        let mut gate = 0.0_f64;
        for path in &options.nb_null_reference {
            let mut n = 0;
            let mut extremes = [0, 0];
            for line in BufReader::new(File::open(path)?).lines() {
                let control: Self = serde_json::from_str(&line?)
                    .map_err(|e| invalid(format!("invalid null reference: {e}")))?;
                if control.contract != self.contract {
                    return Err(invalid(
                        "null reference differs in design, filter, biological stratum, or feature universe",
                    ));
                }
                let (cs, cl) = control.values()?;
                if !inputs.insert(control.counts)
                    || control.donors.into_iter().any(|id| !donors.insert(id))
                {
                    return Err(invalid(
                        "repeated donor or count matrix in null calibration",
                    ));
                }
                n += 1usize;
                extremes[0] += usize::from(cs <= s);
                extremes[1] += usize::from(cl <= l);
            }
            let p = combined_rank(n, extremes)?;
            eprintln!(
                "Null calibration used {n} cohorts from {}. Combined rank p = {p}",
                path.display()
            );
            gate = gate.max(p);
        }
        Ok(gate)
    }
}

fn combined_rank(n: usize, [sparse, dense]: [usize; 2]) -> Result<f64> {
    if n < 39 {
        return Err(invalid(
            "need at least 39 independent null cohorts per reference for 5% resolution",
        ));
    }
    Ok((2.0 * (1 + sparse.min(dense)) as f64 / (n + 1) as f64).min(1.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ranks_use_independent_cohorts_and_both_predeclared_statistics() {
        assert!(combined_rank(38, [0, 0]).is_err());
        assert_eq!(combined_rank(39, [30, 0]).unwrap(), 0.05);
        assert_eq!(combined_rank(39, [1, 38]).unwrap(), 0.1);
        assert_eq!(combined_rank(99, [99, 99]).unwrap(), 1.0);
    }
}
