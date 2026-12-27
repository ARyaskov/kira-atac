use std::{
    collections::{BTreeMap, BTreeSet, HashMap, HashSet},
    io::BufRead,
    ops::Range,
};

use super::{
    BackgroundWeights, CalledPeak, MAX_EXACT_INTEGER, PeakOptions, binomial_bound, genomic_order,
    invalid, validate_fragment, validate_options,
};
use crate::{
    Error, Result,
    cache::{Cache, FragmentRef},
    matrix::{Feature, contig_lengths},
};

#[derive(Clone, Debug, PartialEq)]
pub struct LocalPeak {
    /// The prespecified bin used for inference. Counts and p- and q-values describe this bin.
    pub test: CalledPeak,
    /// Refined half-open interval within the unmasked segment containing the summit.
    pub start: u64,
    pub end: u64,
    /// Zero-based base with the highest insertion count. Ties favor the leftmost base.
    pub summit: u64,
}

#[derive(Default)]
struct Mask {
    ranges: Vec<(u64, u64)>,
    prefix: Vec<u64>,
}

impl Mask {
    fn finish(&mut self) {
        self.ranges.sort_unstable();
        let mut merged = Vec::<(u64, u64)>::with_capacity(self.ranges.len());
        let mut prefix = vec![0];
        for (start, end) in self.ranges.drain(..) {
            match merged.last_mut() {
                Some(last) if start <= last.1 => last.1 = last.1.max(end),
                _ => merged.push((start, end)),
            }
        }
        for &(start, end) in &merged {
            prefix.push(prefix.last().copied().unwrap_or(0) + (end - start));
        }
        self.ranges = merged;
        self.prefix = prefix;
    }

    fn masked_before(&self, pos: u64) -> u64 {
        let index = self.ranges.partition_point(|&(_, end)| end <= pos);
        let partial = self
            .ranges
            .get(index)
            .map_or(0, |&(start, _)| pos.saturating_sub(start));
        self.prefix.get(index).copied().unwrap_or(0) + partial
    }

    fn callable(&self, start: u64, end: u64) -> u64 {
        end - start - (self.masked_before(end) - self.masked_before(start))
    }

    fn callable_bins(&self, length: u64, width: u64) -> u64 {
        let bins = length.div_ceil(width);
        let fully_masked: u64 = self
            .ranges
            .iter()
            .map(|&(start, end)| {
                let first = start.div_ceil(width);
                let stop = if end == length { bins } else { end / width };
                stop.saturating_sub(first)
            })
            .sum();
        bins - fully_masked
    }

    fn callable_segment(&self, pos: u64, length: u64) -> Option<(u64, u64)> {
        let i = self.ranges.partition_point(|&(_, end)| end <= pos);
        let left = i.checked_sub(1).map_or(0, |i| self.ranges[i].1);
        let right = self.ranges.get(i).map_or(length, |&(start, _)| start);
        (pos < right).then_some((left, right))
    }
}

struct Exposure<'a> {
    mask: &'a Mask,
    weights: Option<super::exposure::WeightedExposure>,
}

impl<'a> Exposure<'a> {
    fn new(mask: &'a Mask, weights: Option<&BackgroundWeights>, contig: &str) -> Self {
        Self {
            mask,
            weights: weights.map(|weights| weights.exposure(contig, &mask.ranges)),
        }
    }

    fn mass(&self, start: u64, end: u64) -> [u128; 2] {
        self.weights.as_ref().map_or_else(
            || [u128::from(self.mask.callable(start, end)); 2],
            |weights| weights.mass(start, end),
        )
    }
}

struct CutIndex {
    positions: Vec<u64>,
    prefix: Vec<[u64; 2]>,
}

impl CutIndex {
    fn new(cuts: BTreeMap<u64, [u64; 2]>) -> Self {
        let mut positions = Vec::with_capacity(cuts.len());
        let mut prefix = Vec::with_capacity(cuts.len() + 1);
        let mut totals = [0, 0];
        prefix.push(totals);
        for (position, counts) in cuts {
            positions.push(position);
            for (total, count) in totals.iter_mut().zip(counts) {
                *total += count;
            }
            prefix.push(totals);
        }
        Self { positions, prefix }
    }

    fn lower_bound(&self, point: u64) -> usize {
        self.positions.partition_point(|&pos| pos < point)
    }

    fn counts(&self, first: usize, stop: usize) -> [u64; 2] {
        [
            self.prefix[stop][0] - self.prefix[first][0],
            self.prefix[stop][1] - self.prefix[first][1],
        ]
    }
}

/// Test insertions against each scale of local flank, correcting across all
/// bins with callable bases. The input must be grouped in lexical contig
/// order, as in a KATAC cache. Coordinates within each contig may be unordered.
pub fn call_local_peaks<'a>(
    fragments: impl IntoIterator<Item = FragmentRef<'a>>,
    genome_sizes: &[(String, u64)],
    options: &PeakOptions,
    excluded: &[Feature],
    radii: &[u64],
) -> Result<Vec<LocalPeak>> {
    call_local_peaks_with_weights(fragments, genome_sizes, options, excluded, radii, None)
}

/// Use externally supplied exposure to account for local variation in the
/// background insertion rate. The exposure track must match the genome.
pub fn call_local_peaks_with_weights<'a>(
    fragments: impl IntoIterator<Item = FragmentRef<'a>>,
    genome_sizes: &[(String, u64)],
    options: &PeakOptions,
    excluded: &[Feature],
    radii: &[u64],
    weights: Option<&BackgroundWeights>,
) -> Result<Vec<LocalPeak>> {
    let test = LocalTest::new(radii, 0.0)?;
    let plan = LocalPlan::new(genome_sizes, options, excluded, test, weights)?;
    plan.call_grouped(
        fragments.into_iter().map(|f| Ok(InputRow::Borrowed(f))),
        None,
        true,
    )
}

pub(super) enum InputRow<'a> {
    Borrowed(FragmentRef<'a>),
    Owned(crate::fragment::Fragment),
}

/// Fix the eligible radii and correlation before examining the tested cuts.
#[derive(Clone, Copy)]
pub(super) struct LocalTest<'a> {
    radii: &'a [u64],
    rho: f64,
    bounds: Option<&'a [[f64; 2]]>,
    calibration_error: f64,
}

impl<'a> LocalTest<'a> {
    pub(super) fn new(radii: &'a [u64], rho: f64) -> Result<Self> {
        validate_radii(radii)?;
        if !(0.0..1.0).contains(&rho) {
            return Err(invalid("background rho must be finite and in [0, 1)"));
        }
        Ok(Self {
            radii,
            rho,
            bounds: None,
            calibration_error: 0.0,
        })
    }

    pub(super) fn calibrated(
        radii: &'a [u64],
        bounds: &'a BackgroundBounds,
        max_q: f64,
    ) -> Result<Self> {
        validate_radii(radii)?;
        if !(0.0 <= bounds.error && bounds.error < max_q) {
            return Err(invalid(
                "background calibration error must be in [0, max q)",
            ));
        }
        Ok(Self {
            radii,
            rho: 0.0,
            bounds: Some(&bounds.by_radius),
            calibration_error: bounds.error,
        })
    }

    fn probability(self, scale: usize, endpoint: usize, trials: u64, observed: u64, p: f64) -> f64 {
        let binomial = binomial_bound(trials, observed, p);
        if let Some(bounds) = self.bounds {
            let rho_upper = bounds[scale][endpoint];
            if binomial == 1.0 || rho_upper == 0.0 {
                return binomial;
            }
            return binomial.max(factorial_bound(trials, observed, p, rho_upper));
        }
        if self.rho == 0.0 || binomial == 1.0 {
            return binomial;
        }
        binomial.max(beta_binomial_tail(trials, observed, p, self.rho))
    }
}

fn validate_radii(radii: &[u64]) -> Result<()> {
    if radii.is_empty() || radii.contains(&0) {
        return Err(invalid(
            "local peak calling requires positive background radii",
        ));
    }
    Ok(())
}

pub(super) struct BackgroundBounds {
    error: f64,
    by_radius: Vec<[f64; 2]>,
}

pub(super) fn read_background_bounds(
    reader: impl BufRead,
    radii: &[u64],
    bin_size: u64,
) -> Result<BackgroundBounds> {
    validate_radii(radii)?;
    let mut lines = reader.lines();
    let error = lines
        .next()
        .transpose()?
        .and_then(|line| {
            line.strip_prefix("calibration_error\t")?
                .parse::<f64>()
                .ok()
        })
        .filter(|error| (0.0..1.0).contains(error))
        .ok_or_else(|| invalid("missing or invalid background calibration error"))?;
    let bins = lines
        .next()
        .transpose()?
        .and_then(|line| line.strip_prefix("bin_size\t")?.parse::<u64>().ok());
    if bins != Some(bin_size) {
        return Err(invalid(
            "background rho bounds must match the tested bin size",
        ));
    }
    if lines.next().transpose()?.as_deref() != Some("radius\tleft_rho_upper\tright_rho_upper") {
        return Err(invalid("invalid background rho bounds header"));
    }
    let mut bounds = HashMap::new();
    for line in lines {
        let line = line?;
        let mut fields = line.split('\t');
        let row_error = || invalid("invalid background rho bounds row");
        let radius = fields
            .next()
            .and_then(|x| x.parse::<u64>().ok())
            .ok_or_else(row_error)?;
        let mut read_bound = || {
            fields
                .next()
                .and_then(|x| x.parse::<f64>().ok())
                .filter(|x| (0.0..=1.0).contains(x))
                .ok_or_else(row_error)
        };
        let values = [read_bound()?, read_bound()?];
        if fields.next().is_some() || bounds.insert(radius, values).is_some() {
            return Err(row_error());
        }
    }
    let radii_error = || invalid("background rho bounds must match the tested radii exactly");
    let ordered = radii
        .iter()
        .map(|radius| bounds.remove(radius).ok_or_else(radii_error))
        .collect::<Result<Vec<_>>>()?;
    if !bounds.is_empty() {
        return Err(radii_error());
    }
    Ok(BackgroundBounds {
        error,
        by_radius: ordered,
    })
}

pub(super) struct LocalPlan<'a> {
    lengths: HashMap<&'a str, u64>,
    masks: HashMap<&'a str, Mask>,
    n_bins: u64,
    options: &'a PeakOptions,
    test: LocalTest<'a>,
    weights: Option<&'a BackgroundWeights>,
}

impl<'a> LocalPlan<'a> {
    pub(super) fn call_grouped<'b>(
        &self,
        fragments: impl Iterator<Item = Result<InputRow<'b>>>,
        selection: Option<&HashSet<String>>,
        lexical: bool,
    ) -> Result<Vec<LocalPeak>> {
        let plan = self;
        let (options, test, weights) = (self.options, self.test, self.weights);
        let empty_mask = Mask::default();
        let mut called = Vec::new();
        let mut cuts = BTreeMap::<u64, [u64; 2]>::new();
        let mut current = None;
        let mut fragment_count = 0_u64;
        let mut finished = HashSet::new();
        let mut seen = HashSet::new();
        for (ordinal, item) in fragments.enumerate() {
            crate::resources::checkpoint(ordinal)?;
            let row = item?;
            let fragment = match &row {
                InputRow::Borrowed(r) => *r,
                InputRow::Owned(f) => FragmentRef::from(f),
            };

            let (contig, length) = validate_fragment(fragment, &plan.lengths)?;
            if let Some(selection) = selection {
                let Some(barcode) = selection.get(fragment.barcode) else {
                    continue;
                };
                seen.insert(barcode);
            }
            fragment_count += 1;
            if fragment_count > MAX_EXACT_INTEGER {
                return Err(invalid("peak calling supports at most 2^53 fragment rows"));
            }
            if let Some((name, len)) = current.filter(|&(name, _)| name != contig) {
                finished.insert(name);
                if finished.contains(contig) {
                    return Err(invalid("peak input has a repeated contig group"));
                }
                if lexical && name > contig {
                    return Err(invalid("local peak calling requires lexical contig order"));
                }
                analyze_contig(
                    name,
                    (len, 0..len),
                    &Exposure::new(plan.masks.get(name).unwrap_or(&empty_mask), weights, name),
                    std::mem::take(&mut cuts),
                    options,
                    test,
                    &mut called,
                );
            }
            current = Some((contig, length));
            let mask = plan.masks.get(contig).unwrap_or(&empty_mask);
            for (endpoint, position) in [fragment.start, fragment.end - 1].into_iter().enumerate() {
                if mask.callable_segment(position, length).is_some() {
                    cuts.entry(position).or_default()[endpoint] += 1;
                }
            }
        }
        if selection.is_some_and(|ids| ids.len() != seen.len()) {
            return Err(invalid("peak barcode is absent from input"));
        }
        if let Some((contig, length)) = current {
            analyze_contig(
                contig,
                (length, 0..length),
                &Exposure::new(
                    plan.masks.get(contig).unwrap_or(&empty_mask),
                    weights,
                    contig,
                ),
                cuts,
                options,
                test,
                &mut called,
            );
        }

        Ok(finalize_peaks(
            called,
            plan.n_bins,
            options.max_q_value,
            test.calibration_error,
        ))
    }

    pub(super) fn new(
        genome_sizes: &'a [(String, u64)],
        options: &'a PeakOptions,
        excluded: &'a [Feature],
        test: LocalTest<'a>,
        weights: Option<&'a BackgroundWeights>,
    ) -> Result<Self> {
        validate_options(options)?;
        let lengths = contig_lengths(genome_sizes)?;
        if let Some(weights) = weights {
            weights.check_genome(&lengths)?;
        }
        lengths
            .values()
            .try_fold(0_u64, |sum, length| sum.checked_add(*length))
            .filter(|bases| (1..=MAX_EXACT_INTEGER).contains(bases))
            .ok_or_else(|| invalid("peak calling requires a genome of 1 to 2^53 bases"))?;

        let mut masks = HashMap::<&str, Mask>::new();
        for feature in excluded {
            if lengths
                .get(feature.contig.as_str())
                .is_none_or(|&length| feature.start >= feature.end || feature.end > length)
            {
                return Err(Error::Invalid(format!(
                    "peak mask is outside the supplied genome: {}:{}-{}",
                    feature.contig, feature.start, feature.end,
                )));
            }
            masks
                .entry(&feature.contig)
                .or_default()
                .ranges
                .push((feature.start, feature.end));
        }
        masks.values_mut().for_each(Mask::finish);

        let empty_mask = Mask::default();
        let n_bins = lengths
            .iter()
            .map(|(&contig, &length)| {
                masks
                    .get(contig)
                    .unwrap_or(&empty_mask)
                    .callable_bins(length, options.bin_size)
            })
            .sum::<u64>();
        if n_bins == 0 {
            return Err(invalid("peak masks leave no callable genome bases"));
        }

        Ok(Self {
            lengths,
            masks,
            n_bins,
            options,
            test,
            weights,
        })
    }

    pub(super) fn call_blocks(
        &self,
        cache: &Cache,
        selected: Option<&HashSet<String>>,
        block_bins: u64,
    ) -> Result<Vec<LocalPeak>> {
        if block_bins == 0 {
            return Err(invalid("local block size must be positive"));
        }
        let width = self.options.bin_size.saturating_mul(block_bins);
        let radius = *self
            .test
            .radii
            .iter()
            .max()
            .expect("validated positive radii");
        let keep = |f: &FragmentRef<'_>| selected.is_none_or(|ids| ids.contains(f.barcode));
        let empty_mask = Mask::default();
        let mut occupied = BTreeMap::<&str, BTreeSet<u64>>::new();
        let mut fragment_count = 0_u64;
        for fragment in cache.fragments().filter(keep) {
            let (contig, length) = validate_fragment(fragment, &self.lengths)?;
            fragment_count += 1;
            if fragment_count > MAX_EXACT_INTEGER {
                return Err(invalid("peak calling supports at most 2^53 fragment rows"));
            }
            let mask = self.masks.get(contig).unwrap_or(&empty_mask);
            for position in [fragment.start, fragment.end - 1] {
                if mask.callable_segment(position, length).is_some() {
                    occupied.entry(contig).or_default().insert(position / width);
                }
            }
        }

        let mut called = Vec::new();
        for (contig, blocks) in occupied {
            let length = self.lengths[contig];
            let mask = self.masks.get(contig).unwrap_or(&empty_mask);
            let exposure = Exposure::new(mask, self.weights, contig);
            for block in blocks {
                crate::resources::check_rss()?;
                let start = block * width;
                let central = start..start.saturating_add(width).min(length);
                let halo = central.start.saturating_sub(radius)
                    ..central.end.saturating_add(radius).min(length);
                let mut cuts = BTreeMap::<u64, [u64; 2]>::new();
                for fragment in cache.query(contig, halo.start, halo.end)?.filter(keep) {
                    for (endpoint, position) in
                        [fragment.start, fragment.end - 1].into_iter().enumerate()
                    {
                        if halo.contains(&position)
                            && mask.callable_segment(position, length).is_some()
                        {
                            cuts.entry(position).or_default()[endpoint] += 1;
                        }
                    }
                }
                analyze_contig(
                    contig,
                    (length, central),
                    &exposure,
                    cuts,
                    self.options,
                    self.test,
                    &mut called,
                );
            }
        }
        Ok(finalize_peaks(
            called,
            self.n_bins,
            self.options.max_q_value,
            self.test.calibration_error,
        ))
    }
}

fn finalize_peaks(
    mut called: Vec<LocalPeak>,
    n_bins: u64,
    max_q_value: f64,
    calibration_error: f64,
) -> Vec<LocalPeak> {
    called.sort_unstable_by(|left, right| {
        left.test
            .p_value
            .total_cmp(&right.test.p_value)
            .then_with(|| genomic_order(&left.test, &right.test))
    });
    let penalty = n_bins as f64 * harmonic_upper_bound(n_bins);
    let mut best = 1.0_f64;
    for (index, peak) in called.iter_mut().enumerate().rev() {
        best = best.min(peak.test.p_value * (penalty / (index + 1) as f64));
        // With independent calibration, the conditional BY guarantee applies
        // when every bound covers. The false discovery proportion is at most
        // one on the remaining event.
        peak.test.q_value = calibration_error + (1.0 - calibration_error) * best;
    }
    called.retain(|peak| peak.test.q_value <= max_q_value);
    called.sort_unstable_by(|left, right| genomic_order(&left.test, &right.test));
    called
}

fn analyze_contig(
    contig: &str,
    (length, central): (u64, Range<u64>),
    exposure: &Exposure<'_>,
    cuts: BTreeMap<u64, [u64; 2]>,
    options: &PeakOptions,
    test: LocalTest<'_>,
    called: &mut Vec<LocalPeak>,
) {
    let index = CutIndex::new(cuts);
    let mut first = index.lower_bound(central.start);
    let last = index.lower_bound(central.end);
    while first < last {
        let start = index.positions[first] / options.bin_size * options.bin_size;
        let end = start.saturating_add(options.bin_size).min(length);
        let stop = index.lower_bound(end);
        let counts = index.counts(first, stop);
        let insertions = counts[0] + counts[1];
        if insertions < options.min_insertions {
            // Treat this test as having p = 1 while retaining it in the universe.
            first = stop;
            continue;
        }
        let bin_mass = exposure.mass(start, end);
        let mut per_endpoint = [0.0_f64; 2];
        let mut testable = true;
        for (scale, &radius) in test.radii.iter().enumerate() {
            let left = start.saturating_sub(radius);
            let right = end.saturating_add(radius).min(length);
            let local_mass = exposure.mass(left, right);
            if local_mass == bin_mass {
                testable = false;
                break;
            }
            // Condition on the observed counts in this bin and its flanks together.
            // Under the supplied local rate, condition an endpoint on lying
            // in the neighborhood and use the bin's fraction of its mass.
            let totals = index.counts(index.lower_bound(left), index.lower_bound(right));
            for endpoint in 0..2 {
                per_endpoint[endpoint] = per_endpoint[endpoint].max(test.probability(
                    scale,
                    endpoint,
                    totals[endpoint],
                    counts[endpoint],
                    bin_mass[endpoint] as f64 / local_mass[endpoint] as f64,
                ));
            }
        }

        // Demand enrichment against every radius for the same endpoint class.
        // Test the two classes with Bonferroni, allowing dependence between mates.
        let p = (2.0 * per_endpoint[0].min(per_endpoint[1])).min(1.0);
        // BY adjustments cannot be smaller than their raw p-values. Omitting
        // these large values leaves all reportable adjusted values unchanged.
        if testable && p <= options.max_q_value {
            let summit_index = (first..stop)
                .max_by_key(|&i| {
                    let count = index.counts(i, i + 1);
                    (count[0] + count[1], std::cmp::Reverse(i))
                })
                .expect("occupied bin");
            let summit = index.positions[summit_index];
            let (left, right) = exposure
                .mask
                .callable_segment(summit, length)
                .expect("indexed insertion is callable");
            let refined_first = first.max(index.lower_bound(left));
            let refined_stop = stop.min(index.lower_bound(right));
            called.push(LocalPeak {
                test: CalledPeak {
                    contig: contig.to_owned(),
                    start,
                    end,
                    insertions,
                    p_value: p,
                    q_value: 1.0,
                },
                start: index.positions[refined_first],
                end: index.positions[refined_stop - 1] + 1,
                summit,
            });
        }
        first = stop;
    }
}

// Limit direct summation. For deeper neighborhoods use a factorial moment
// bound instead of discarding all evidence for enrichment.
const MAX_BETA_BINOMIAL_TRIALS: u64 = 65_536;

fn beta_binomial_tail(trials: u64, observed: u64, p: f64, rho: f64) -> f64 {
    if observed == 0 || p >= 1.0 {
        return 1.0;
    }
    if p <= 0.0 {
        return f64::MIN_POSITIVE;
    }

    if trials > MAX_BETA_BINOMIAL_TRIALS {
        return factorial_bound(trials, observed, p, rho);
    }

    // Use alpha and beta multiplied by rho to avoid division by small rho.
    // Start in the far tail, avoiding cancellation in 1 - CDF.
    let a = p * (1.0 - rho);
    let b = (1.0 - p) * (1.0 - rho);
    let mut log_mass = (0..trials)
        .map(|i| -(b / (a + i as f64 * rho)).ln_1p())
        .sum::<f64>();
    let mut tail = log_mass.exp();
    for k in (observed + 1..=trials).rev() {
        let failures = (trials - k) as f64;
        let k = k as f64;
        let ratio = (k / (failures + 1.0)) * ((b + failures * rho) / (a + (k - 1.0) * rho));
        log_mass += ratio.ln();
        tail += log_mass.exp();
    }
    tail.clamp(f64::MIN_POSITIVE, 1.0)
}

// Apply Markov's inequality to (X)_r for X conditional on its beta rate.
// Ratios of consecutive bounds increase up to r = observed. Every order
// is valid separately, so stopping early only sacrifices tightness.
fn factorial_bound(trials: u64, observed: u64, p: f64, rho: f64) -> f64 {
    let scale = 1.0 - rho;
    let mut bound = 1.0;
    for i in 0..observed.min(4096) {
        let rate = if i == 0 {
            p
        } else {
            (p * scale + i as f64 * rho) / (scale + i as f64 * rho)
        };
        let ratio = (trials - i) as f64 / (observed - i) as f64 * rate;
        if ratio >= 1.0 {
            break;
        }
        // Round toward a larger upper bound after the floating operations.
        bound *= (ratio * (1.0 + 16.0 * f64::EPSILON)).min(1.0);
        if bound <= f64::MIN_POSITIVE {
            return f64::MIN_POSITIVE;
        }
    }
    bound
}

// Sum a fixed-size prefix and bound the remaining terms by a decreasing integral.
fn harmonic_upper_bound(n: u64) -> f64 {
    let direct = n.min(4096);
    let prefix: f64 = (1..=direct).map(|rank| 1.0 / rank as f64).sum();
    if n == direct {
        prefix
    } else {
        prefix + (n as f64 / direct as f64).ln()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deep_neighborhoods_keep_conservative_probability() {
        assert_eq!(
            beta_binomial_tail(MAX_BETA_BINOMIAL_TRIALS + 1, 100, 0.1, 0.05),
            1.0
        );
        assert!((factorial_bound(30, 30, 0.2, 1.0) - 0.2).abs() < 1e-14);
        let deep = beta_binomial_tail(90_000, 60_000, 0.2, 0.05);
        assert!(deep > 0.0 && deep < 0.001);
        for n in 1..65 {
            for observed in 1..=n {
                for (p, rho) in [(0.1, 0.001), (0.25, 0.05), (0.9, 0.7)] {
                    let exact = beta_binomial_tail(n, observed, p, rho);
                    let bound = factorial_bound(n, observed, p, rho);
                    assert!(bound <= 1.0 && bound >= exact * (1.0 - 1e-11));
                }
            }
        }
        assert!((beta_binomial_tail(1, 1, 0.125, 0.9) - 0.125).abs() < 1e-15);
    }

    #[test]
    fn mask_exposure_and_hypotheses_match_basewise_counts() {
        for length in 1_u64..30 {
            let mut mask = Mask {
                ranges: vec![
                    (0, length / 3),
                    (length / 4, length / 2),
                    (length - 1, length),
                ],
                ..Mask::default()
            };
            let callable: Vec<_> = (0..length)
                .map(|base| !mask.ranges.iter().any(|&(s, e)| s <= base && base < e))
                .collect();
            mask.finish();
            for start in 0..length {
                for end in start..=length {
                    assert_eq!(
                        mask.callable(start, end),
                        callable[start as usize..end as usize]
                            .iter()
                            .filter(|&&base| base)
                            .count() as u64,
                    );
                }
            }
            for width in 1..=length + 1 {
                assert_eq!(
                    mask.callable_bins(length, width),
                    callable
                        .chunks(width as usize)
                        .filter(|bin| bin.iter().any(|&base| base))
                        .count() as u64,
                );
            }
        }
    }
}
