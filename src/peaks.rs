//! Insertion enrichment and sample-supported peak consensus.

mod exposure;
mod local;

pub use exposure::BackgroundWeights;
pub use local::{LocalPeak, call_local_peaks, call_local_peaks_with_weights};

use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs::File,
    io::{BufRead, Write},
    path::{Path, PathBuf},
};

use clap::{Args, ValueEnum};

use crate::{
    Error, Result,
    cache::{Cache, FragmentRef},
    fragment::{CoordinateState, Fragment, buffered_input, valid_identifier},
    matrix::{Feature, contig_lengths, read_bed, valid_label},
};

const MAX_EXACT_INTEGER: u64 = 1 << 53;

#[derive(Clone, Copy, Debug)]
pub struct PeakOptions {
    pub bin_size: u64,
    pub max_q_value: f64,
    pub min_insertions: u64,
    pub coordinates: CoordinateState,
}

#[derive(Clone, Debug, PartialEq)]
pub struct CalledPeak {
    pub contig: String,
    pub start: u64,
    pub end: u64,
    pub insertions: u64,
    pub p_value: f64,
    pub q_value: f64,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, ValueEnum)]
pub enum PeakMethod {
    #[default]
    FixedBin,
    Local,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, ValueEnum)]
pub enum PeakBoundaries {
    #[default]
    Refined,
    Tested,
}

#[derive(Args, Debug, Default)]
pub struct PeakDesign {
    /// Background model for insertion enrichment.
    #[arg(long, value_enum, default_value = "fixed-bin")]
    pub method: PeakMethod,
    /// BED intervals to exclude from local tests.
    #[arg(long)]
    pub blacklist: Option<PathBuf>,
    /// BED intervals with inadequate mappability to exclude from local tests.
    #[arg(long)]
    pub unmappable: Option<PathBuf>,
    /// Flank widths on each side of a tested bin, in bases (local defaults: 5000,20000).
    #[arg(long = "background-radius", value_delimiter = ',')]
    pub background_radii: Vec<u64>,
    /// Complete positive integer per-base exposure track for local tests.
    #[arg(long)]
    pub background_weights: Option<PathBuf>,
    /// Conditional beta-binomial correlation from independent controls (zero uses the binomial bound).
    #[arg(long, default_value_t = 0.0, allow_negative_numbers = true)]
    pub background_rho: f64,
    /// TSV with simultaneous upper bounds on correlation for each radius and endpoint.
    #[arg(long, conflicts_with = "background_rho")]
    pub background_rho_bounds: Option<PathBuf>,
    /// Use refined or tested intervals as the first three local BED columns.
    #[arg(long, value_enum, default_value = "refined")]
    pub peak_boundaries: PeakBoundaries,
    /// Number of primary bins indexed per local block (default 2048).
    #[arg(long)]
    pub local_block_bins: Option<u64>,
    /// One complete barcode per line for a single cell population or replicate.
    #[arg(long)]
    pub barcodes: Option<PathBuf>,
}

pub fn analyze(
    cache: &Cache,
    sizes: &[(String, u64)],
    options: &PeakOptions,
    design: &PeakDesign,
    writer: &mut dyn Write,
) -> Result<()> {
    if options.coordinates != cache.metadata().coordinate_state {
        return Err(invalid("peak coordinate state differs from the cache"));
    }
    if design.method == PeakMethod::FixedBin
        && (design.blacklist.is_some()
            || design.unmappable.is_some()
            || !design.background_radii.is_empty()
            || design.background_weights.is_some()
            || design.background_rho != 0.0
            || design.background_rho_bounds.is_some()
            || design.local_block_bins.is_some()
            || design.peak_boundaries != PeakBoundaries::Refined)
    {
        return Err(invalid(
            "masks, local background options, and tested peak boundaries require --method local",
        ));
    }

    let barcodes = design
        .barcodes
        .as_deref()
        .map(|path| read_peak_barcodes(cache, path))
        .transpose()?;
    match design.method {
        PeakMethod::FixedBin => {
            let fragments = cache.fragments().filter(|fragment| {
                barcodes
                    .as_ref()
                    .is_none_or(|keep| keep.contains(fragment.barcode))
            });
            for peak in call_peaks_from(fragments, sizes, options)? {
                writeln!(
                    writer,
                    "{}\t{}\t{}\t{}:{}-{}\t{}\t{}\t{}",
                    peak.contig,
                    peak.start,
                    peak.end,
                    peak.contig,
                    peak.start,
                    peak.end,
                    peak.insertions,
                    peak.p_value,
                    peak.q_value,
                )?;
            }
        }
        PeakMethod::Local => {
            local_analysis(sizes, options, design, writer, |plan| {
                plan.call_blocks(
                    cache,
                    barcodes.as_ref(),
                    design.local_block_bins.unwrap_or(2048),
                )
            })?;
        }
    }
    Ok(())
}

/// Consume explicitly adjusted, coordinate-collapsed fragments in contiguous
/// contig groups. The multiple-testing family still spans the full dictionary.
pub fn analyze_stream(
    records: impl Iterator<Item = Result<Fragment>>,
    sizes: &[(String, u64)],
    options: &PeakOptions,
    design: &PeakDesign,
    writer: &mut dyn Write,
) -> Result<()> {
    if design.method != PeakMethod::Local || design.local_block_bins.is_some() {
        return Err(invalid(
            "adjusted fragment input requires --method local without --local-block-bins",
        ));
    }
    let selection = design
        .barcodes
        .as_deref()
        .map(crate::qc::read_barcode_list)
        .transpose()?;
    local_analysis(sizes, options, design, writer, |plan| {
        plan.call_grouped(
            records.map(|r| r.map(local::InputRow::Owned)),
            selection.as_ref(),
            false,
        )
    })
}

fn local_analysis(
    sizes: &[(String, u64)],
    options: &PeakOptions,
    design: &PeakDesign,
    writer: &mut dyn Write,
    call: impl FnOnce(&local::LocalPlan<'_>) -> Result<Vec<local::LocalPeak>>,
) -> Result<()> {
    let mut masks = Vec::new();
    for path in [&design.blacklist, &design.unmappable]
        .into_iter()
        .flatten()
    {
        masks.extend(read_bed(buffered_input(File::open(path)?)?)?);
    }
    let radii = if design.background_radii.is_empty() {
        &[5_000, 20_000]
    } else {
        design.background_radii.as_slice()
    };
    let weights = design
        .background_weights
        .as_ref()
        .map(|path| BackgroundWeights::read(buffered_input(File::open(path)?)?, sizes))
        .transpose()?;
    let bounds = design
        .background_rho_bounds
        .as_ref()
        .map(|path| {
            local::read_background_bounds(
                buffered_input(File::open(path)?)?,
                radii,
                options.bin_size,
            )
        })
        .transpose()?;
    let test = match &bounds {
        None => local::LocalTest::new(radii, design.background_rho)?,
        Some(bounds) if design.background_rho == 0.0 => {
            local::LocalTest::calibrated(radii, bounds, options.max_q_value)?
        }
        Some(_) => return Err(invalid("choose either background bounds or a fixed rho")),
    };
    let plan = local::LocalPlan::new(sizes, options, &masks, test, weights.as_ref())?;
    let peaks = call(&plan)?;
    if peaks.is_empty() && bounds.is_some() {
        eprintln!(
            "warning: no local peaks passed the calibrated bounds; check background transfer and sensitivity before interpreting an empty result"
        );
    }
    for peak in peaks {
        let (start, end) = match design.peak_boundaries {
            PeakBoundaries::Refined => (peak.start, peak.end),
            PeakBoundaries::Tested => (peak.test.start, peak.test.end),
        };
        writeln!(
            writer,
            "{}\t{}\t{}\t{}:{}-{}\t{}\t{}\t{}\t{}\t{}\t{}",
            peak.test.contig,
            start,
            end,
            peak.test.contig,
            peak.test.start,
            peak.test.end,
            peak.test.insertions,
            peak.test.p_value,
            peak.test.q_value,
            peak.summit,
            peak.test.start,
            peak.test.end,
        )?;
    }
    Ok(())
}

fn read_peak_barcodes(cache: &Cache, path: &Path) -> Result<HashSet<String>> {
    let mut barcodes = HashSet::new();
    for (index, line) in buffered_input(File::open(path)?)?.lines().enumerate() {
        let barcode = line?;
        if !valid_identifier(&barcode) {
            return Err(Error::Invalid(format!(
                "invalid peak barcode at line {}",
                index + 1,
            )));
        }
        if cache.for_barcode(&barcode).len() == 0 {
            return Err(Error::Invalid(format!(
                "peak barcode is absent from cache: {barcode}"
            )));
        }
        if !barcodes.insert(barcode) {
            return Err(Error::Invalid(format!(
                "duplicate peak barcode at line {}",
                index + 1,
            )));
        }
    }
    if barcodes.is_empty() {
        return Err(invalid("peak barcode list is empty"));
    }
    Ok(barcodes)
}

/// An occupied window with evidence of insertion enrichment against a uniform
/// per-base background over all supplied contigs, including terminal bins.
///
/// Each fragment row contributes one observation to each of two separate
/// endpoint series, at start and end - 1. Read support is unweighted. With
/// independent fragment rows and a uniform placement null, each endpoint
/// series has a conditional binomial count given the number of rows. The
/// reported per-bin p-value is twice the smaller one-sided Chernoff upper tail
/// bound, capped at one. This adjustment permits dependence between mates.
///
/// Benjamini-Hochberg adjustment includes the whole fixed-bin universe.
/// Empty bins implicitly have a p-value of one. The count filter applies
/// after adjustment. The model assumes no local background, mappability, or
/// sequence bias, and BH q-values carry no general guarantee for arbitrary
/// dependence between bins.
pub fn call_peaks(
    fragments: &[Fragment],
    genome_sizes: &[(String, u64)],
    options: &PeakOptions,
) -> Result<Vec<CalledPeak>> {
    call_peaks_from(
        fragments.iter().map(FragmentRef::from),
        genome_sizes,
        options,
    )
}

/// Call fixed-width enriched windows directly from borrowed fragment records.
pub fn call_peaks_from<'a>(
    fragments: impl Iterator<Item = FragmentRef<'a>>,
    genome_sizes: &[(String, u64)],
    options: &PeakOptions,
) -> Result<Vec<CalledPeak>> {
    validate_options(options)?;
    let lengths = contig_lengths(genome_sizes)?;
    let genome_bases = lengths
        .values()
        .try_fold(0_u64, |sum, length| sum.checked_add(*length))
        .filter(|bases| (1..=MAX_EXACT_INTEGER).contains(bases))
        .ok_or_else(|| invalid("peak calling requires a genome of 1 to 2^53 bases"))?;
    let window_count: u64 = lengths
        .values()
        .map(|length| length.div_ceil(options.bin_size))
        .sum();
    let mut fragment_count = 0_u64;
    let mut observed = HashMap::<(&str, u64), [u64; 2]>::new();
    for fragment in fragments {
        let (contig, _) = validate_fragment(fragment, &lengths)?;
        fragment_count += 1;
        if fragment_count > MAX_EXACT_INTEGER {
            return Err(invalid("peak calling supports at most 2^53 fragment rows"));
        }
        for (endpoint, coordinate) in [fragment.start, fragment.end - 1].into_iter().enumerate() {
            let bin = coordinate / options.bin_size;
            observed.entry((contig, bin)).or_default()[endpoint] += 1;
        }
    }

    let mut candidates: Vec<_> = observed
        .into_iter()
        .map(|((contig, bin), counts)| {
            let start = bin * options.bin_size;
            let end = start.saturating_add(options.bin_size).min(lengths[contig]);
            let null_probability = (end - start) as f64 / genome_bases as f64;
            // Both tests use the same null. The smaller upper tail is from the larger count.
            let upper_tail =
                binomial_bound(fragment_count, counts[0].max(counts[1]), null_probability);
            CalledPeak {
                contig: contig.to_owned(),
                start,
                end,
                insertions: counts[0] + counts[1],
                p_value: (2.0 * upper_tail).min(1.0),
                q_value: 1.0,
            }
        })
        .collect();
    candidates.sort_unstable_by(|left, right| {
        left.p_value
            .total_cmp(&right.p_value)
            .then_with(|| genomic_order(left, right))
    });
    let mut monotone = 1.0_f64;
    for (rank, candidate) in candidates.iter_mut().enumerate().rev() {
        monotone = monotone.min(candidate.p_value * window_count as f64 / (rank + 1) as f64);
        candidate.q_value = monotone;
    }
    candidates.retain(|peak| {
        peak.q_value <= options.max_q_value && peak.insertions >= options.min_insertions
    });
    candidates.sort_unstable_by(genomic_order);
    Ok(candidates)
}

fn validate_options(options: &PeakOptions) -> Result<()> {
    if options.coordinates != CoordinateState::Tn5Adjusted {
        return Err(invalid("peak calling requires Tn5-adjusted coordinates"));
    }
    if options.bin_size == 0
        || options.min_insertions == 0
        || !(0.0 < options.max_q_value && options.max_q_value <= 1.0)
    {
        return Err(invalid(
            "invalid peak window, insertion threshold or q-value",
        ));
    }
    Ok(())
}

fn validate_fragment<'a>(
    fragment: FragmentRef<'_>,
    lengths: &HashMap<&'a str, u64>,
) -> Result<(&'a str, u64)> {
    if !valid_label(fragment.contig)
        || !valid_label(fragment.barcode)
        || fragment.support == 0
        || fragment.start >= fragment.end
    {
        return Err(invalid("invalid fragment in peak caller input"));
    }
    let (&contig, &length) = lengths.get_key_value(fragment.contig).ok_or_else(|| {
        Error::Invalid(format!(
            "fragment contig is missing from genome sizes: {}",
            fragment.contig
        ))
    })?;
    if fragment.end > length {
        return Err(Error::Invalid(format!(
            "fragment extends beyond contig {contig}"
        )));
    }
    Ok((contig, length))
}

fn genomic_order(left: &CalledPeak, right: &CalledPeak) -> std::cmp::Ordering {
    (&left.contig, left.start).cmp(&(&right.contig, right.start))
}

fn binomial_bound(trials: u64, observed: u64, p: f64) -> f64 {
    if trials == 0 {
        return 1.0;
    }
    let trials = trials as f64;
    let proportion = observed as f64 / trials;
    if proportion <= p {
        return 1.0;
    }
    // The Bernoulli KL divergence gives the optimized one-sided Chernoff
    // bound. Handle x = 1 by continuity to avoid log(0).
    let first = proportion * (proportion.ln() - p.ln());
    let second = if proportion == 1.0 {
        0.0
    } else {
        (1.0 - proportion) * ((-proportion).ln_1p() - (-p).ln_1p())
    };
    (-(first + second).max(0.0) * trials)
        .exp()
        .max(f64::MIN_POSITIVE)
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ConsensusPeak {
    pub contig: String,
    pub start: u64,
    pub end: u64,
    pub sample_support: usize,
}

#[derive(Clone, Copy)]
struct Boundary<'a> {
    position: u64,
    sample: &'a str,
    starting: bool,
}

/// Return maximal spans with an unchanged set of supporting samples and at
/// least the requested distinct sample count. Overlapping, duplicated or
/// touching intervals from one sample contribute a single vote at each base.
/// This is deterministic replicate support by interval overlap.
pub fn consensus_peaks<'a>(
    sets: impl IntoIterator<Item = (&'a str, &'a [Feature])>,
    min_samples: usize,
) -> Result<Vec<ConsensusPeak>> {
    if min_samples == 0 {
        return Err(invalid("consensus requires a positive sample threshold"));
    }
    let mut contigs = BTreeMap::<&str, Vec<Boundary<'a>>>::new();
    for (sample, features) in sets {
        if !valid_label(sample) {
            return Err(invalid("invalid consensus sample identifier"));
        }
        for feature in features {
            if !valid_label(&feature.contig) || feature.start >= feature.end {
                return Err(invalid("invalid consensus peak interval"));
            }
            let boundaries = contigs.entry(&feature.contig).or_default();
            boundaries.push(Boundary {
                position: feature.start,
                sample,
                starting: true,
            });
            boundaries.push(Boundary {
                position: feature.end,
                sample,
                starting: false,
            });
        }
    }

    let mut peaks = Vec::new();
    for (contig, mut boundaries) in contigs {
        boundaries.sort_unstable_by_key(|boundary| (boundary.position, boundary.sample));
        let mut active = HashMap::<&str, usize>::new();
        let mut run_start = boundaries[0].position;
        for at_position in boundaries.chunk_by(|left, right| left.position == right.position) {
            let previous_support = active.len();
            let mut change = false;
            for sample in at_position.chunk_by(|left, right| left.sample == right.sample) {
                let sample_id = sample[0].sample;
                let starting = sample.iter().filter(|boundary| boundary.starting).count();
                let ending = sample.len() - starting;
                let before = active.get(sample_id).copied().unwrap_or(0);
                let after = before + starting - ending;
                if after == 0 {
                    active.remove(sample_id);
                } else {
                    active.insert(sample_id, after);
                }
                change |= (before == 0) != (after == 0);
            }
            if change {
                let position = at_position[0].position;
                if previous_support >= min_samples && run_start < position {
                    peaks.push(ConsensusPeak {
                        contig: contig.to_owned(),
                        start: run_start,
                        end: position,
                        sample_support: previous_support,
                    });
                }
                run_start = position;
            }
        }
    }
    Ok(peaks)
}

fn invalid(message: &str) -> Error {
    Error::Invalid(message.to_owned())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() < 1e-12,
            "expected {expected}, got {actual}"
        );
    }

    #[test]
    fn one_sided_bound_is_conservative_against_small_exact_binomials() {
        for n in 1_u64..=20 {
            for p in [0.01_f64, 0.125, 1.0 / 3.0, 0.5, 0.9] {
                for k in 0..=n {
                    let exact_tail: f64 = (k..=n)
                        .map(|successes| {
                            let combinations = (1..=successes)
                                .fold(1_u64, |value, step| value * (n + 1 - step) / step);
                            combinations as f64
                                * p.powi(successes as i32)
                                * (1.0 - p).powi((n - successes) as i32)
                        })
                        .sum();
                    let bound = binomial_bound(n, k, p);
                    assert!(
                        bound + 1e-12 >= exact_tail,
                        "{n} trials, {k} observed, p={p}"
                    );
                    assert!((0.0..=1.0).contains(&bound));
                }
            }
        }
    }

    #[test]
    fn clipped_bin_probability_and_empty_bin_correction() -> Result<()> {
        let sizes = [("chr1".into(), 12), ("chr2".into(), 8)];
        let fragments: Vec<_> = (0..5)
            .map(|index| Fragment {
                contig: "chr1".into(),
                start: 10,
                end: 12,
                barcode: format!("cell{index}"),
                support: 9,
                strand: None,
            })
            .collect();
        let mut options = PeakOptions {
            bin_size: 5,
            max_q_value: 0.05,
            min_insertions: 10,
            coordinates: CoordinateState::Tn5Adjusted,
        };
        let peaks = call_peaks(&fragments, &sizes, &options)?;
        let [peak] = peaks.as_slice() else {
            panic!("expected the sole enriched terminal bin");
        };
        assert_eq!(
            (&*peak.contig, peak.start, peak.end, peak.insertions),
            ("chr1", 10, 12, 10)
        );
        // Each endpoint series puts all five observations in a bin covering
        // 2/20 of the genome. The bound equals the exact tail at k = n.
        near(peak.p_value, 2.0 * 0.1_f64.powi(5));
        // Both contigs have five fixed bins in total, including four empty ones.
        near(peak.q_value, peak.p_value * 5.0);

        options.max_q_value = 0.00005;
        assert!(call_peaks(&fragments, &sizes, &options)?.is_empty());
        options.coordinates = CoordinateState::Unknown;
        assert!(call_peaks(&fragments, &sizes, &options).is_err());
        Ok(())
    }

    #[test]
    fn minimum_insertions_does_not_change_other_q_values() -> Result<()> {
        let sizes = [("chr1".into(), 101)];
        let fragments: Vec<_> = (0..10)
            .map(|index| {
                let (start, end) = if index < 6 { (0, 3) } else { (100, 101) };
                Fragment {
                    contig: "chr1".into(),
                    start,
                    end,
                    barcode: format!("cell{index}"),
                    support: 1,
                    strand: None,
                }
            })
            .collect();
        let mut options = PeakOptions {
            bin_size: 10,
            max_q_value: 1.0,
            min_insertions: 1,
            coordinates: CoordinateState::Tn5Adjusted,
        };
        let initial = call_peaks(&fragments, &sizes, &options)?;
        assert_eq!(initial.len(), 2);
        assert!(initial[0].p_value > initial[1].p_value);
        near(initial[0].q_value, initial[0].p_value * 11.0 / 2.0);
        options.min_insertions = 12;
        let higher_threshold = call_peaks(&fragments, &sizes, &options)?;
        assert_eq!(higher_threshold, initial[..1]);
        Ok(())
    }

    #[test]
    fn consensus_splits_at_sample_changes_without_double_counting() -> Result<()> {
        let feature = |start, end| Feature {
            id: format!("{start}-{end}"),
            contig: "chr1".into(),
            start,
            end,
        };
        let sample_a = [feature(0, 3), feature(1, 4), feature(4, 5)];
        let sample_b = [feature(2, 8)];
        let sample_c = [feature(5, 9)];
        let repeated_a = [feature(0, 5)];
        let sets = [
            ("a", &sample_a[..]),
            ("b", &sample_b[..]),
            ("c", &sample_c[..]),
            ("a", &repeated_a[..]),
        ];
        let peaks = consensus_peaks(sets, 2)?;
        assert_eq!(
            peaks
                .iter()
                .map(|peak| (&*peak.contig, peak.start, peak.end, peak.sample_support))
                .collect::<Vec<_>>(),
            [("chr1", 2, 5, 2), ("chr1", 5, 8, 2)]
        );
        assert_eq!(consensus_peaks(sets.into_iter().rev(), 2)?, peaks);
        assert!(consensus_peaks(sets, 3)?.is_empty());
        assert!(consensus_peaks(sets, 0).is_err());
        Ok(())
    }
}
