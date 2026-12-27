use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs::File,
    io::{BufRead, Write},
    path::{Path, PathBuf},
};

use clap::Args;

use super::{
    MotifEnrichment, MotifOccurrence, adjust_bh, motif_ids, validate_occurrences,
    validated_universe,
};
use crate::{Error, Result, fragment::buffered_input, resampling::PermutationRng};

/// Coarsened exact matching options for the motif test.
#[derive(Args, Debug, Default)]
pub struct Matching {
    /// Declared panel containing one motif ID per line.
    #[arg(long)]
    pub motif_universe: Option<PathBuf>,
    /// Peak TSV containing GC, width, baseline accessibility, mappability and promoter status.
    #[arg(long)]
    pub peak_covariates: Option<PathBuf>,
    /// Equal-width GC fraction bins (default 10).
    #[arg(long, requires = "peak_covariates")]
    pub gc_bins: Option<u32>,
    /// Width bin in bases (default 500).
    #[arg(long, requires = "peak_covariates")]
    pub width_bin_bp: Option<u64>,
    /// Bin width on the log2(1 + baseline accessibility) scale (default 1).
    #[arg(long, requires = "peak_covariates")]
    pub accessibility_log2_bin: Option<f64>,
    /// Equal-width mappability fraction bins (default 10).
    #[arg(long, requires = "peak_covariates")]
    pub mappability_bins: Option<u32>,
    /// Random labelings for the matched test (default 9999).
    #[arg(long, requires = "peak_covariates")]
    pub permutations: Option<u32>,
    /// Random seed for reproducible matched tests (default 0).
    #[arg(long, requires = "peak_covariates")]
    pub seed: Option<u64>,
    /// Optional TSV of covariate balance before and after matching.
    #[arg(long, requires = "peak_covariates")]
    pub balance_out: Option<PathBuf>,
}

pub struct MotifAnalysis {
    pub results: Vec<MotifEnrichment>,
    balance: Option<Balance>,
}

impl MotifAnalysis {
    pub fn write_balance(&self, writer: impl Write) -> Result<()> {
        self.balance
            .as_ref()
            .ok_or_else(|| invalid("balance requires matched motif enrichment"))?
            .write(writer)
    }
}

const COVARIATES: [&str; 5] = [
    "gc",
    "width_bp",
    "log2_accessibility_plus_one",
    "mappability",
    "promoter",
];

#[derive(Clone, Copy)]
struct Bins {
    gc: u32,
    width: u64,
    accessibility: f64,
    mappability: u32,
}

impl Bins {
    fn new(options: &Matching) -> Result<Self> {
        let bins = Self {
            gc: options.gc_bins.unwrap_or(10),
            width: options.width_bin_bp.unwrap_or(500),
            accessibility: options.accessibility_log2_bin.unwrap_or(1.0),
            mappability: options.mappability_bins.unwrap_or(10),
        };
        if bins.gc == 0
            || bins.width == 0
            || !bins.accessibility.is_finite()
            || bins.accessibility <= 0.0
            || bins.mappability == 0
        {
            return Err(invalid(
                "motif bin widths and counts must be finite and positive",
            ));
        }
        Ok(bins)
    }
}

#[derive(Clone, Copy)]
struct Covariates {
    gc: f64,
    width: u64,
    accessibility_log2: f64,
    mappability: f64,
    promoter: bool,
}

impl Covariates {
    fn values(self) -> [f64; 5] {
        [
            self.gc,
            self.width as f64,
            self.accessibility_log2,
            self.mappability,
            f64::from(u8::from(self.promoter)),
        ]
    }

    fn key(self, bins: Bins) -> Result<(u32, u64, u64, u32, bool)> {
        let access_bin = (self.accessibility_log2 / bins.accessibility).floor();
        if access_bin >= u64::MAX as f64 {
            return Err(invalid("accessibility bin index exceeds supported range"));
        }
        Ok((
            fraction_bin(self.gc, bins.gc),
            (self.width - 1) / bins.width,
            access_bin as u64,
            fraction_bin(self.mappability, bins.mappability),
            self.promoter,
        ))
    }
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn fraction_bin(value: f64, bins: u32) -> u32 {
    ((value * f64::from(bins)) as u32).min(bins - 1)
}

fn read_covariates(path: &Path, background: &HashSet<&str>) -> Result<HashMap<String, Covariates>> {
    let mut lines = buffered_input(File::open(path)?)?.lines();
    let expected = "peak_id\tgc\twidth\taccessibility\tmappability\tpromoter";
    if lines.next().transpose()?.as_deref() != Some(expected) {
        return Err(invalid(format!(
            "expected peak covariate header {expected}"
        )));
    }
    let mut table = HashMap::with_capacity(background.len());
    for line in lines {
        let line = line?;
        let mut fields = line.split('\t');
        let fields = std::array::from_fn(|_| fields.next());
        let [
            Some(id),
            Some(gc),
            Some(width),
            Some(accessibility),
            Some(mappability),
            Some(promoter),
            None,
        ] = fields
        else {
            return Err(invalid("expected six peak covariate columns"));
        };
        if !background.contains(id) {
            return Err(invalid(format!(
                "covariate peak is outside the background: {id}"
            )));
        }
        let number = |field: &str, label: &str| {
            field
                .parse::<f64>()
                .ok()
                .filter(|value| value.is_finite())
                .ok_or_else(|| invalid(format!("invalid {label} for peak {id}")))
        };
        let fraction = |field, label| {
            let value = number(field, label)?;
            if (0.0..=1.0).contains(&value) {
                Ok(value)
            } else {
                Err(invalid(format!("{label} must lie in [0, 1] for peak {id}")))
            }
        };
        let width = width
            .parse::<u64>()
            .ok()
            .filter(|&width| width > 0)
            .ok_or_else(|| invalid(format!("invalid width for peak {id}")))?;
        let accessibility = number(accessibility, "accessibility")?;
        if accessibility < 0.0 {
            return Err(invalid(format!("negative accessibility for peak {id}")));
        }
        let covariates = Covariates {
            gc: fraction(gc, "GC")?,
            width,
            accessibility_log2: accessibility.ln_1p() / std::f64::consts::LN_2,
            mappability: fraction(mappability, "mappability")?,
            promoter: match promoter {
                "0" => false,
                "1" => true,
                _ => return Err(invalid(format!("promoter must be 0 or 1 for peak {id}"))),
            },
        };
        if table.insert(id.into(), covariates).is_some() {
            return Err(invalid(format!("duplicate covariates for peak {id}")));
        }
    }
    if table.len() != background.len() {
        return Err(invalid(
            "missing covariates for one or more background peaks",
        ));
    }
    Ok(table)
}

#[derive(Default)]
struct Stratum {
    members: Vec<usize>,
    selected: usize,
    first_selected: Option<usize>,
}

#[derive(Default)]
struct Moments {
    count: usize,
    mean: [f64; 5],
    residual: [f64; 5],
}

impl Moments {
    fn push(&mut self, values: [f64; 5]) {
        self.count += 1;
        for (j, value) in values.into_iter().enumerate() {
            let difference = value - self.mean[j];
            self.mean[j] += difference / self.count as f64;
            self.residual[j] += difference * (value - self.mean[j]);
        }
    }

    fn variance(&self, j: usize) -> f64 {
        self.residual[j] / self.count as f64
    }
}

struct Balance {
    selected: Moments,
    controls: Moments,
    weighted_controls: [f64; 5],
    matched_controls: usize,
    strata: usize,
    permutations: u32,
    seed: u64,
    bins: Bins,
}

impl Balance {
    fn write(&self, mut writer: impl Write) -> Result<()> {
        writeln!(
            writer,
            "#permutations={} seed={} gc_bins={} width_bin_bp={} accessibility_log2_bin={} mappability_bins={}",
            self.permutations,
            self.seed,
            self.bins.gc,
            self.bins.width,
            self.bins.accessibility,
            self.bins.mappability
        )?;
        writeln!(
            writer,
            "covariate\tselected_peaks\tall_control_peaks\tmatched_control_peaks\tmatched_strata\tselected_mean\tunmatched_control_mean\tweighted_matched_control_mean\tunmatched_smd\tmatched_smd\tunmatched_mean_difference\tmatched_mean_difference\tunmatched_balance\tmatched_balance"
        )?;
        for (j, name) in COVARIATES.iter().enumerate() {
            let standardizer =
                ((self.selected.variance(j) + self.controls.variance(j)) * 0.5).sqrt();
            let compare = |control_mean: f64| {
                let delta = self.selected.mean[j] - control_mean;
                let tolerance = 32.0
                    * f64::EPSILON
                    * self.selected.mean[j].abs().max(control_mean.abs()).max(1.0);
                let (standardized, status) = if standardizer > 0.0 {
                    let standardized = delta / standardizer;
                    let status = if standardized.abs() > 0.1 {
                        "imbalance"
                    } else {
                        "within_smd_0.1"
                    };
                    (standardized.to_string(), status)
                } else {
                    let status = if delta.abs() > tolerance {
                        "different_constants"
                    } else {
                        "equal_constants"
                    };
                    ("NA".into(), status)
                };
                (delta, standardized, status)
            };
            let (unmatched_delta, unmatched_smd, unmatched_balance) =
                compare(self.controls.mean[j]);
            let (matched_delta, matched_smd, matched_balance) = compare(self.weighted_controls[j]);
            writeln!(
                writer,
                "{name}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{unmatched_smd}\t{matched_smd}\t{unmatched_delta}\t{matched_delta}\t{unmatched_balance}\t{matched_balance}",
                self.selected.count,
                self.controls.count,
                self.matched_controls,
                self.strata,
                self.selected.mean[j],
                self.controls.mean[j],
                self.weighted_controls[j],
            )?;
        }
        writer.flush()?;
        Ok(())
    }
}

/// Use the classic hypergeometric test or condition on selected counts in
/// each occupied covariate stratum. Every selected peak must have at least
/// one unselected control in its stratum.
pub fn analyze(
    background: &[String],
    selected: &[String],
    occurrences: &[MotifOccurrence],
    options: &Matching,
) -> Result<MotifAnalysis> {
    let motif_universe = options
        .motif_universe
        .as_deref()
        .map(|path| -> Result<Vec<String>> {
            Ok(buffered_input(File::open(path)?)?
                .lines()
                .collect::<std::io::Result<_>>()?)
        })
        .transpose()?;
    let Some(path) = &options.peak_covariates else {
        return Ok(MotifAnalysis {
            results: super::motif_enrichment_in_universe(
                background,
                selected,
                occurrences,
                motif_universe.as_deref(),
            )?,
            balance: None,
        });
    };
    let bins = Bins::new(options)?;
    let permutations = options.permutations.unwrap_or(9_999);
    if selected.is_empty() || permutations == 0 {
        return Err(invalid(
            "matched motifs require selected peaks and positive permutations",
        ));
    }
    let seed = options.seed.unwrap_or(0);
    let (universe, selected) = validated_universe(background, selected)?;
    validate_occurrences(&universe, occurrences)?;
    let table = read_covariates(path, &universe)?;
    let mut ids: Vec<_> = universe.into_iter().collect();
    ids.sort_unstable();

    let mut selected_moments = Moments::default();
    let mut all_controls = Moments::default();
    let mut groups = BTreeMap::new();
    for (index, &id) in ids.iter().enumerate() {
        let attributes = table[id];
        let stratum: &mut Stratum = groups.entry(attributes.key(bins)?).or_default();
        stratum.members.push(index);
        if selected.contains(id) {
            stratum.selected += 1;
            stratum.first_selected.get_or_insert(index);
            selected_moments.push(attributes.values());
        } else {
            all_controls.push(attributes.values());
        }
    }

    let mut groups: Vec<_> = groups
        .into_values()
        .filter(|stratum| stratum.selected > 0)
        .collect();
    let mut matched = vec![false; ids.len()];
    let mut matched_controls = 0;
    let mut weighted_controls = [0.0; 5];
    for stratum in &groups {
        if stratum.members.len() == stratum.selected {
            let first = stratum.first_selected.expect("selected stratum");
            return Err(invalid(format!(
                "no matched control for selected peak {}",
                ids[first]
            )));
        }
        let mut controls = Moments::default();
        for &peak in &stratum.members {
            matched[peak] = true;
            if !selected.contains(ids[peak]) {
                controls.push(table[ids[peak]].values());
            }
        }
        matched_controls += controls.count;
        let weight = stratum.selected as f64 / selected.len() as f64;
        for (mean, stratum_mean) in weighted_controls.iter_mut().zip(controls.mean) {
            *mean += weight * stratum_mean;
        }
    }

    let peak_ids: HashMap<_, _> = ids
        .iter()
        .enumerate()
        .map(|(index, &id)| (id, index))
        .collect();
    let motifs = motif_ids(occurrences, motif_universe.as_deref())?;
    let motif_ids: HashMap<_, _> = motifs
        .iter()
        .enumerate()
        .map(|(index, &id)| (id, index))
        .collect();
    let mut hits = vec![Vec::new(); ids.len()];
    let mut matched_counts = vec![0; motifs.len()];
    let mut observed = vec![0; motifs.len()];
    for occurrence in occurrences {
        let peak = peak_ids[occurrence.peak_id.as_str()];
        if matched[peak] {
            let motif = motif_ids[occurrence.motif_id.as_str()];
            hits[peak].push(motif);
            matched_counts[motif] += 1;
            observed[motif] += usize::from(selected.contains(ids[peak]));
        }
    }

    let mut rng = PermutationRng(seed);
    let mut tail = vec![1_u64; motifs.len()];
    let mut sampled = vec![0; motifs.len()];
    for _ in 0..permutations {
        sampled.fill(0);
        for stratum in &mut groups {
            let members = &mut stratum.members;
            // Partial Fisher–Yates produces a uniform subset for every initial
            // ordering, so reuse the updated ordering on the next draw.
            for slot in 0..stratum.selected {
                let other = slot + rng.below(members.len() - slot);
                members.swap(slot, other);
                for &motif in &hits[members[slot]] {
                    sampled[motif] += 1;
                }
            }
        }
        for ((tail, &sampled), &observed) in tail.iter_mut().zip(&sampled).zip(&observed) {
            *tail += u64::from(sampled >= observed);
        }
    }
    let mut results: Vec<_> = motifs
        .into_iter()
        .enumerate()
        .map(|(i, motif_id)| MotifEnrichment {
            motif_id: motif_id.into(),
            background_peaks: matched_controls + selected.len(),
            selected_peaks: selected.len(),
            background_with_motif: matched_counts[i],
            selected_with_motif: observed[i],
            p_value: tail[i] as f64 / (f64::from(permutations) + 1.0),
            q_value: 1.0,
        })
        .collect();
    adjust_bh(&mut results);
    Ok(MotifAnalysis {
        results,
        balance: Some(Balance {
            selected: selected_moments,
            controls: all_controls,
            weighted_controls,
            matched_controls,
            strata: groups.len(),
            permutations,
            seed,
            bins,
        }),
    })
}
