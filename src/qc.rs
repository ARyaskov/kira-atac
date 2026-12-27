//! Native fragment QC with explicit units and unavailable ratios.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, Write};
use std::ops::ControlFlow;

use crate::cache::FragmentRef;
use crate::fragment::{CoordinateState, Fragment, Strand};
use crate::matrix::{
    Feature, FeatureIndex, checked_add, contig_lengths, data_lines, valid_label, validate_fragment,
};
use crate::{Error, Result};

mod calibrated;
mod wells;
pub use wells::call_wells;
mod peak_split;
mod selection;
pub use selection::{
    CallingPolicy, CellFilters, call_stream, call_stream_bounded, call_summary, read_barcode_list,
    select,
};

/// Window and length conventions. Endpoint coordinates always follow the cache.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, clap::ValueEnum, serde::Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Profile {
    #[default]
    Native,
    SignacFast,
    Archr,
    /// ArchR TSS score with a minimum flank density and three decimal places.
    #[value(name = "archr-tss")]
    ArchrTss,
}

impl Profile {
    pub fn windows(self) -> TssOptions {
        match self {
            Self::Native => TssOptions::default(),
            Self::SignacFast => TssOptions {
                center_radius: 500,
                flank_start: 901,
                flank_end: 1000,
            },
            Self::Archr | Self::ArchrTss => TssOptions {
                center_radius: 50,
                flank_start: 1901,
                flank_end: 2000,
            },
        }
    }
}

#[derive(Clone, Debug)]
pub struct QcOptions {
    pub tss_cohort: Option<HashSet<String>>,
    pub deduplication: crate::provenance::Deduplication,
    pub profile: Profile,
    pub coordinates: CoordinateState,
    pub mitochondrial_contigs: Vec<String>,
    pub nucleosome_free_max: u64,
    pub mononucleosome_max: u64,
    pub dinucleosome_max: u64,
    pub trinucleosome_max: u64,
}

impl QcOptions {
    pub fn new(coordinates: CoordinateState) -> Self {
        Self {
            coordinates,
            tss_cohort: None,
            deduplication: Default::default(),
            profile: Profile::Native,
            mitochondrial_contigs: Vec::new(),
            nucleosome_free_max: 147,
            mononucleosome_max: 294,
            dinucleosome_max: 441,
            trinucleosome_max: 588,
        }
    }
}

#[derive(Clone, Debug)]
pub struct TssSite {
    pub contig: String,
    pub position: u64,
    pub strand: Strand,
}

/// Radius and flank distance bounds are inclusive. There is one central
/// segment and two flanking segments. All units are bases.
#[derive(Clone, Copy, Debug, serde::Serialize)]
pub struct TssOptions {
    pub center_radius: u64,
    pub flank_start: u64,
    pub flank_end: u64,
}

impl Default for TssOptions {
    fn default() -> Self {
        Self {
            center_radius: 50,
            flank_start: 900,
            flank_end: 1_000,
        }
    }
}

/// Interpret the 5-prime position of each stranded BED6 interval as a TSS.
pub fn read_tss_bed(reader: impl BufRead) -> Result<Vec<TssSite>> {
    let mut sites = Vec::new();
    for result in data_lines(reader) {
        let (line_number, line) = result?;
        let mut columns = line.split('\t');
        let contig = columns.next().unwrap_or_default();
        let invalid = || Error::Invalid(format!("invalid stranded TSS BED6 at line {line_number}"));
        let start = columns
            .next()
            .and_then(|value| value.parse::<u64>().ok())
            .ok_or_else(invalid)?;
        let end = columns
            .next()
            .and_then(|value| value.parse::<u64>().ok())
            .ok_or_else(invalid)?;
        if !valid_label(contig) || start >= end {
            return Err(invalid());
        }
        let (position, strand) = match columns.nth(2) {
            Some("+") => (start, Strand::Forward),
            Some("-") => (end - 1, Strand::Reverse),
            _ => return Err(invalid()),
        };
        sites.push(TssSite {
            contig: contig.to_owned(),
            position,
            strand,
        });
    }
    Ok(sites)
}

#[derive(Debug)]
pub struct TssIndex {
    sites: HashMap<String, Vec<(u64, bool)>>,
    lengths: HashMap<String, u64>,
    options: TssOptions,
    archr_scored: bool,
    center_bases: u64,
    flank_bases: u64,
}

impl TssIndex {
    pub fn new(sites: &[TssSite], sizes: &[(String, u64)], options: TssOptions) -> Result<Self> {
        Self::new_for_profile(sites, sizes, options, Profile::Native)
    }

    pub fn new_for_profile(
        sites: &[TssSite],
        sizes: &[(String, u64)],
        options: TssOptions,
        profile: Profile,
    ) -> Result<Self> {
        if options.center_radius >= options.flank_start
            || options.flank_start > options.flank_end
            || options.flank_end > i64::MAX as u64
        {
            return Err(Error::Invalid(
                "expected center radius < flank start <= flank end <= i64::MAX".into(),
            ));
        }
        let lengths = contig_lengths(sizes)?
            .into_iter()
            .map(|(name, size)| (name.to_owned(), size))
            .collect();
        let mut index = Self {
            sites: HashMap::new(),
            lengths,
            options,
            archr_scored: profile == Profile::ArchrTss,
            center_bases: 0,
            flank_bases: 0,
        };
        for site in sites {
            let length = index.lengths.get(&site.contig).ok_or_else(|| {
                Error::Invalid(format!(
                    "TSS contig absent from genome sizes: {}",
                    site.contig
                ))
            })?;
            if site.position >= *length {
                return Err(Error::Invalid(format!(
                    "TSS past end of contig {}",
                    site.contig
                )));
            }
            index.sites.entry(site.contig.clone()).or_default().push((
                site.position,
                !index.archr_scored && site.strand == Strand::Reverse,
            ));
        }
        for (contig, positions) in &mut index.sites {
            let length = index.lengths[contig];
            positions.sort_unstable();
            positions.dedup();
            for (position, _) in positions {
                let left = *position;
                let right = length - 1 - *position;
                checked_add(&mut index.center_bases, 1)?;
                for reach in [left, right] {
                    checked_add(&mut index.center_bases, reach.min(options.center_radius))?;
                    let flank = reach
                        .min(options.flank_end)
                        .saturating_sub(options.flank_start - 1);
                    checked_add(&mut index.flank_bases, flank)?;
                }
            }
        }
        Ok(index)
    }

    fn check_fragment(&self, fragment: FragmentRef<'_>) -> Result<()> {
        match self.lengths.get(fragment.contig) {
            Some(length) if fragment.end <= *length => Ok(()),
            Some(_) => Err(Error::Invalid(format!(
                "fragment past end of contig {}",
                fragment.contig
            ))),
            None => Err(Error::Invalid(format!(
                "fragment contig absent from genome sizes: {}",
                fragment.contig
            ))),
        }
    }

    fn record_insertions(
        &self,
        fragment: FragmentRef<'_>,
        cell: &mut CellQc,
        profile: &mut BTreeMap<i64, u64>,
    ) -> Result<()> {
        self.check_fragment(fragment)?;
        let Some(sites) = self.sites.get(fragment.contig) else {
            return Ok(());
        };
        for cut in [fragment.start, fragment.end - 1] {
            let first = sites
                .partition_point(|(site, _)| *site < cut.saturating_sub(self.options.flank_end));
            let end = sites
                .partition_point(|(site, _)| *site <= cut.saturating_add(self.options.flank_end));
            for &(position, reverse) in &sites[first..end] {
                let distance = cut.abs_diff(position);
                if distance <= self.options.center_radius {
                    checked_add(&mut cell.tss_center_insertions, 1)?;
                } else if distance >= self.options.flank_start {
                    checked_add(&mut cell.tss_flank_insertions, 1)?;
                }
                let mut oriented = distance as i64;
                if (cut < position) != reverse {
                    oriented = -oriented;
                }
                checked_add(profile.entry(oriented).or_default(), 1)?;
            }
        }
        Ok(())
    }
}

#[derive(Debug)]
pub struct CellQc {
    pub deduplication: crate::provenance::Deduplication,
    pub barcode: String,
    /// Number of fragment records supplied for this barcode.
    pub fragments: u64,
    pub supporting_pairs: u64,
    pub mitochondrial_fragments: Option<u64>,
    pub fragments_in_peaks: Option<u64>,
    pub supporting_pairs_in_peaks: Option<u64>,
    pub insertions_in_peaks: Option<u64>,
    pub accessible_peaks: Option<usize>,
    pub fragments_in_blacklist: Option<u64>,
    pub nucleosome_free_fragments: u64,
    pub mononucleosome_fragments: u64,
    pub dinucleosome_fragments: u64,
    pub trinucleosome_fragments: u64,
    pub tss_center_insertions: u64,
    pub tss_flank_insertions: u64,
    pub tss_enrichment: Option<f64>,
    pub tss_flank_imputed: bool,
}

fn ratio(numerator: u64, denominator: u64) -> Option<f64> {
    (denominator != 0).then(|| numerator as f64 / denominator as f64)
}

impl CellQc {
    pub fn duplicate_fraction(&self) -> Option<f64> {
        if self.deduplication != crate::provenance::Deduplication::Collapsed {
            return None;
        }
        self.excess_support_fraction()
    }
    pub fn excess_support_fraction(&self) -> Option<f64> {
        ratio(
            self.supporting_pairs - self.fragments,
            self.supporting_pairs,
        )
    }

    pub fn mitochondrial_fraction(&self) -> Option<f64> {
        ratio(self.mitochondrial_fragments?, self.fragments)
    }

    pub fn fragment_frip(&self) -> Option<f64> {
        ratio(self.fragments_in_peaks?, self.fragments)
    }

    pub fn read_support_frip(&self) -> Option<f64> {
        ratio(self.supporting_pairs_in_peaks?, self.supporting_pairs)
    }

    pub fn insertion_frip(&self) -> Option<f64> {
        ratio(self.insertions_in_peaks?, self.fragments.checked_mul(2)?)
    }

    pub fn blacklist_fraction(&self) -> Option<f64> {
        ratio(self.fragments_in_blacklist?, self.fragments)
    }

    pub fn nucleosome_signal(&self) -> Option<f64> {
        ratio(
            self.mononucleosome_fragments,
            self.nucleosome_free_fragments,
        )
    }
}

#[derive(Debug)]
pub struct QcReport {
    pub tss_cohort_size: usize,
    pub profile: Profile,
    pub tss_windows: Option<TssOptions>,
    pub cells: Vec<CellQc>,
    pub fragment_lengths: BTreeMap<u64, u64>,
    /// Nonzero aggregate cut-site counts by strand-oriented offset.
    pub tss_profile: Option<BTreeMap<i64, u64>>,
}

struct CellAccumulator {
    row: CellQc,
    hit_peaks: Option<HashSet<usize>>,
}

impl CellAccumulator {
    fn new(
        barcode: &str,
        mitochondrial: bool,
        peaks: bool,
        insertions: bool,
        blacklist: bool,
    ) -> Self {
        Self {
            row: CellQc {
                deduplication: Default::default(),
                barcode: barcode.to_owned(),
                fragments: 0,
                supporting_pairs: 0,
                mitochondrial_fragments: mitochondrial.then_some(0),
                fragments_in_peaks: peaks.then_some(0),
                supporting_pairs_in_peaks: peaks.then_some(0),
                insertions_in_peaks: (peaks && insertions).then_some(0),
                accessible_peaks: None,
                fragments_in_blacklist: blacklist.then_some(0),
                nucleosome_free_fragments: 0,
                mononucleosome_fragments: 0,
                dinucleosome_fragments: 0,
                trinucleosome_fragments: 0,
                tss_center_insertions: 0,
                tss_flank_insertions: 0,
                tss_enrichment: None,
                tss_flank_imputed: false,
            },
            hit_peaks: peaks.then(HashSet::new),
        }
    }
}

pub fn compute(
    fragments: &[Fragment],
    peaks: Option<&[Feature]>,
    blacklist: Option<&[Feature]>,
    options: &QcOptions,
) -> Result<QcReport> {
    compute_with_tss(fragments, peaks, blacklist, options, None)
}

/// Compute QC for one sample. Body-overlap metrics have one denominator unit
/// per input record. Insertion metrics require an explicitly adjusted source.
pub fn compute_with_tss(
    fragments: &[Fragment],
    peaks: Option<&[Feature]>,
    blacklist: Option<&[Feature]>,
    options: &QcOptions,
    tss: Option<&TssIndex>,
) -> Result<QcReport> {
    compute_from(
        fragments.iter().map(FragmentRef::from),
        peaks,
        blacklist,
        options,
        tss,
    )
}

/// Compute QC from borrowed fragments, retaining per-cell and interval state.
pub fn compute_from<'a>(
    fragments: impl IntoIterator<Item = FragmentRef<'a>>,
    peaks: Option<&[Feature]>,
    blacklist: Option<&[Feature]>,
    options: &QcOptions,
    tss: Option<&TssIndex>,
) -> Result<QcReport> {
    compute_inner(fragments, peaks, blacklist, options, tss, false)
}

/// Traverse one cell at a time so only one peak membership set is live.
pub fn compute_cache(
    cache: &crate::cache::Cache,
    peaks: Option<&[Feature]>,
    blacklist: Option<&[Feature]>,
    options: &QcOptions,
    tss: Option<&TssIndex>,
) -> Result<QcReport> {
    if options.coordinates != cache.metadata().coordinate_state {
        return Err(Error::Invalid("QC coordinates disagree with cache".into()));
    }
    let mut opts = options.clone();
    opts.deduplication = cache.resolved_deduplication(opts.deduplication)?;
    compute_inner(
        (0..cache.barcode_names().len()).flat_map(|id| cache.by_cell_id(id)),
        peaks,
        blacklist,
        &opts,
        tss,
        true,
    )
}
fn compute_inner<'a>(
    fragments: impl IntoIterator<Item = FragmentRef<'a>>,
    peaks: Option<&[Feature]>,
    blacklist: Option<&[Feature]>,
    options: &QcOptions,
    tss: Option<&TssIndex>,
    grouped: bool,
) -> Result<QcReport> {
    let thresholds = [
        options.nucleosome_free_max,
        options.mononucleosome_max,
        options.dinucleosome_max,
        options.trinucleosome_max,
    ];
    if thresholds[0] == 0 || thresholds.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Err(Error::Invalid(
            "nucleosome length bounds must be positive and strictly increasing".into(),
        ));
    }
    let adjusted = options.coordinates == CoordinateState::Tn5Adjusted;
    if tss.is_some() && !adjusted {
        return Err(Error::Invalid(
            "TSS enrichment requires Tn5-adjusted fragments".into(),
        ));
    }
    if tss.is_some_and(|index| index.archr_scored != (options.profile == Profile::ArchrTss)) {
        return Err(Error::Invalid(
            "TSS index and QC score profile disagree".into(),
        ));
    }
    let mitochondrial = options
        .mitochondrial_contigs
        .iter()
        .map(String::as_str)
        .collect::<HashSet<_>>();
    let peaks = peaks.map(FeatureIndex::new).transpose()?;
    let blacklist = blacklist.map(FeatureIndex::new).transpose()?;
    let mut accumulators = BTreeMap::<&str, CellAccumulator>::new();
    let mut last = None;
    let mut fragment_lengths = BTreeMap::new();
    let mut tss_profile = tss.map(|_| BTreeMap::new());

    for fragment in fragments {
        validate_fragment(fragment)?;
        if grouped
            && let Some(prev) = last.replace(fragment.barcode)
            && prev != fragment.barcode
            && let Some(prior) = accumulators.get_mut(prev)
        {
            prior.row.accessible_peaks = prior.hit_peaks.take().map(|hits| hits.len());
        }
        let cell = accumulators.entry(fragment.barcode).or_insert_with(|| {
            CellAccumulator::new(
                fragment.barcode,
                !mitochondrial.is_empty(),
                peaks.is_some(),
                adjusted,
                blacklist.is_some(),
            )
        });
        let row = &mut cell.row;
        row.deduplication = options.deduplication;
        checked_add(&mut row.fragments, 1)?;
        checked_add(&mut row.supporting_pairs, fragment.support)?;

        let length = fragment.end - fragment.start;
        checked_add(fragment_lengths.entry(length).or_default(), 1)?;
        match thresholds.partition_point(|bound| *bound <= length) {
            0 => checked_add(&mut row.nucleosome_free_fragments, 1)?,
            1 if options.profile == Profile::SignacFast && length == 147 => {}
            1 => checked_add(&mut row.mononucleosome_fragments, 1)?,
            2 => checked_add(&mut row.dinucleosome_fragments, 1)?,
            3 => checked_add(&mut row.trinucleosome_fragments, 1)?,
            _ => {}
        }
        if let Some(count) = &mut row.mitochondrial_fragments
            && mitochondrial.contains(fragment.contig)
        {
            checked_add(count, 1)?;
        }
        if let Some(peaks) = &peaks {
            let hit_peaks = cell.hit_peaks.as_mut().expect("peak counts configured");
            let mut found = false;
            let _ = peaks.visit::<()>(
                fragment.contig,
                fragment.start,
                fragment.end,
                |peak, _, _| {
                    found = true;
                    hit_peaks.insert(peak);
                    ControlFlow::Continue(())
                },
            );
            if found {
                checked_add(
                    row.fragments_in_peaks
                        .as_mut()
                        .expect("peak counts configured"),
                    1,
                )?;
                checked_add(
                    row.supporting_pairs_in_peaks
                        .as_mut()
                        .expect("peak counts configured"),
                    fragment.support,
                )?;
            }
            if let Some(count) = &mut row.insertions_in_peaks {
                for cut in [fragment.start, fragment.end - 1] {
                    if peaks.overlaps(fragment.contig, cut, cut + 1) {
                        checked_add(count, 1)?;
                    }
                }
            }
        }
        if let (Some(blacklist), Some(count)) = (&blacklist, &mut row.fragments_in_blacklist)
            && blacklist.overlaps(fragment.contig, fragment.start, fragment.end)
        {
            checked_add(count, 1)?;
        }
        if let (Some(tss), Some(profile)) = (tss, &mut tss_profile) {
            tss.record_insertions(fragment, row, profile)?;
        }
    }

    let impute = options.profile == Profile::SignacFast && tss.is_some();
    if let Some(cohort) = &options.tss_cohort
        && (!impute
            || cohort.is_empty()
            || cohort
                .iter()
                .any(|id| !accumulators.contains_key(id.as_str())))
    {
        return Err(Error::Invalid(
            "TSS cohort requires observed barcodes and the signac-fast profile with TSS".into(),
        ));
    }
    let tss_cohort_size = if impute {
        options
            .tss_cohort
            .as_ref()
            .map_or(accumulators.len(), HashSet::len)
    } else {
        0
    };
    let mean_flank = if tss_cohort_size > 0 {
        accumulators
            .values()
            .filter(|c| {
                options
                    .tss_cohort
                    .as_ref()
                    .is_none_or(|cohort| cohort.contains(&c.row.barcode))
            })
            .map(|c| c.row.tss_flank_insertions as f64)
            .sum::<f64>()
            / tss_cohort_size as f64
    } else {
        0.
    };
    let cells = accumulators
        .into_values()
        .map(|mut cell| {
            cell.row.accessible_peaks = cell
                .hit_peaks
                .map(|peaks| peaks.len())
                .or(cell.row.accessible_peaks);
            if let Some(index) = tss.filter(|index| index.archr_scored) {
                // ArchR normalizes by nominal window lengths for a single TSS.
                // Counts pool insertions across distinct unstranded sites.
                if index.center_bases > 0 {
                    let window = 2.0 * index.options.center_radius as f64 + 1.0;
                    let flank = (index.options.flank_end - index.options.flank_start + 1) as f64;
                    let flank_density = (cell.row.tss_flank_insertions as f64 / flank).max(0.2);
                    let score =
                        2.0 * (cell.row.tss_center_insertions as f64 / window) / flank_density;
                    cell.row.tss_enrichment = Some((score * 1000.0).round_ties_even() / 1000.0);
                }
            } else if let Some(index) = tss {
                cell.row.tss_flank_imputed = cell.row.tss_flank_insertions == 0 && mean_flank > 0.;
                cell.row.tss_enrichment = ratio(cell.row.tss_center_insertions, index.center_bases)
                    .zip(
                        ratio(cell.row.tss_flank_insertions, index.flank_bases).map(|flank| {
                            if flank == 0. {
                                mean_flank / index.flank_bases as f64
                            } else {
                                flank
                            }
                        }),
                    )
                    .and_then(|(center, flank)| (flank > 0.0).then(|| center / flank));
            }
            cell.row
        })
        .collect();

    Ok(QcReport {
        tss_cohort_size,
        profile: options.profile,
        tss_windows: tss.map(|index| index.options),
        cells,
        fragment_lengths,
        tss_profile,
    })
}

fn render<T: ToString>(value: Option<T>) -> String {
    value.map_or_else(|| "NA".to_owned(), |value| value.to_string())
}

impl QcReport {
    pub fn write_cells(&self, mut writer: impl Write) -> Result<()> {
        writeln!(
            writer,
            "barcode\tfragments\tsupporting_pairs\tduplicate_fraction\tmitochondrial_fragments\tnuclear_fragments\tmitochondrial_fraction\tfragments_in_peaks\tsupporting_pairs_in_peaks\tinsertions_in_peaks\taccessible_peaks\tfragment_frip\tread_support_frip\tinsertion_frip\tfragments_in_blacklist\tblacklist_fraction\tnucleosome_free_fragments\tmononucleosome_fragments\tdinucleosome_fragments\ttrinucleosome_fragments\tnucleosome_signal\ttss_center_insertions\ttss_flank_insertions\ttss_enrichment\ttss_flank_imputed\texcess_support_fraction"
        )?;
        for row in &self.cells {
            let values = [
                row.barcode.clone(),
                row.fragments.to_string(),
                row.supporting_pairs.to_string(),
                render(row.duplicate_fraction()),
                render(row.mitochondrial_fragments),
                render(
                    row.mitochondrial_fragments
                        .map(|value| row.fragments - value),
                ),
                render(row.mitochondrial_fraction()),
                render(row.fragments_in_peaks),
                render(row.supporting_pairs_in_peaks),
                render(row.insertions_in_peaks),
                render(row.accessible_peaks),
                render(row.fragment_frip()),
                render(row.read_support_frip()),
                render(row.insertion_frip()),
                render(row.fragments_in_blacklist),
                render(row.blacklist_fraction()),
                row.nucleosome_free_fragments.to_string(),
                row.mononucleosome_fragments.to_string(),
                row.dinucleosome_fragments.to_string(),
                row.trinucleosome_fragments.to_string(),
                render(row.nucleosome_signal()),
                render(self.tss_profile.as_ref().map(|_| row.tss_center_insertions)),
                render(self.tss_profile.as_ref().map(|_| row.tss_flank_insertions)),
                render(row.tss_enrichment),
                row.tss_flank_imputed.to_string(),
                render(row.excess_support_fraction()),
            ];
            writeln!(writer, "{}", values.join("\t"))?;
        }
        writer.flush()?;
        Ok(())
    }

    pub fn write_lengths(&self, mut writer: impl Write) -> Result<()> {
        writeln!(writer, "length\tfragments")?;
        for (length, fragments) in &self.fragment_lengths {
            writeln!(writer, "{length}\t{fragments}")?;
        }
        writer.flush()?;
        Ok(())
    }

    pub fn write_tss_profile(&self, mut writer: impl Write) -> Result<()> {
        let profile = self
            .tss_profile
            .as_ref()
            .ok_or_else(|| Error::Invalid("TSS was not configured".into()))?;
        writeln!(writer, "offset\tinsertions")?;
        for (offset, insertions) in profile {
            writeln!(writer, "{offset}\t{insertions}")?;
        }
        writer.flush()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::read_bed;

    fn fragment(contig: &str, barcode: &str, start: u64, end: u64, support: u64) -> Fragment {
        Fragment {
            contig: contig.into(),
            barcode: barcode.into(),
            start,
            end,
            support,
            strand: None,
        }
    }

    #[test]
    fn frip_denominators_and_nucleosome_metrics_have_distinct_units() -> Result<()> {
        let peaks = read_bed("chr1\t1\t3\tleft\nchr1\t2\t5\tright\n".as_bytes())?;
        let blacklist = read_bed("chr1\t7\t9\n".as_bytes())?;
        let fragments = [
            fragment("chrM", "B", 1, 149, 1),
            fragment("chr1", "A", 0, 5, 3),
            fragment("chr1", "A", 8, 10, 1),
        ];
        let mut options = QcOptions::new(CoordinateState::Tn5Adjusted);
        options.mitochondrial_contigs.push("chrM".into());
        let report = compute(&fragments, Some(&peaks), Some(&blacklist), &options)?;
        let [a, b] = report.cells.as_slice() else {
            panic!("expected exactly two observed barcodes");
        };
        assert_eq!((&*a.barcode, a.fragments, a.supporting_pairs), ("A", 2, 4));
        assert_eq!(a.fragment_frip(), Some(0.5));
        assert_eq!(a.read_support_frip(), Some(0.75));
        assert_eq!(a.insertion_frip(), Some(0.25));
        assert_eq!(a.accessible_peaks, Some(2));
        assert_eq!(a.blacklist_fraction(), Some(0.5));
        assert_eq!(a.excess_support_fraction(), Some(0.5));
        assert_eq!(a.duplicate_fraction(), None);
        assert_eq!(a.nucleosome_signal(), Some(0.0));
        assert_eq!(b.mitochondrial_fraction(), Some(1.0));
        assert_eq!(b.mononucleosome_fragments, 1);
        assert_eq!(b.nucleosome_signal(), None);
        assert_eq!(
            report.fragment_lengths,
            BTreeMap::from([(2, 1), (5, 1), (148, 1)])
        );

        options.coordinates = CoordinateState::Unknown;
        let unknown = compute(&fragments, Some(&peaks), None, &options)?;
        assert_eq!(unknown.cells[0].fragment_frip(), Some(0.5));
        assert_eq!(unknown.cells[0].insertion_frip(), None);
        assert_eq!(unknown.cells[0].blacklist_fraction(), None);
        Ok(())
    }

    #[test]
    fn tss_normalizes_clipped_exposure_and_orients_minus_strand_offsets() -> Result<()> {
        let bed = "chr1\t1\t2\tplus\t0\t+\nchr1\t1\t2\tduplicate\t0\t+\nchr1\t6\t8\tminus\t0\t-\n";
        let sites = read_tss_bed(bed.as_bytes())?;
        let sizes = [("chr1".into(), 10)];
        let index = TssIndex::new(
            &sites,
            &sizes,
            TssOptions {
                center_radius: 0,
                flank_start: 2,
                flank_end: 3,
            },
        )?;
        let options = QcOptions::new(CoordinateState::Tn5Adjusted);
        let fragments = [
            fragment("chr1", "A", 1, 5, 8),
            fragment("chr1", "A", 7, 10, 4),
            fragment("chr1", "B", 1, 2, 1),
        ];
        let report = compute_with_tss(&fragments, None, None, &options, Some(&index))?;
        let [a, b] = report.cells.as_slice() else {
            panic!("expected exactly two observed barcodes");
        };
        assert_eq!(a.tss_center_insertions, 2);
        assert_eq!(a.tss_flank_insertions, 3);
        // Genome clipping leaves 2 central bases and 5 flank bases across both TSSs.
        assert_eq!(a.tss_enrichment, Some(5.0 / 3.0));
        assert_eq!(b.tss_enrichment, None);
        assert_eq!(
            report.tss_profile,
            Some(BTreeMap::from([(-2, 1), (0, 4), (3, 2)]))
        );
        assert!(
            compute_with_tss(
                &fragments,
                None,
                None,
                &QcOptions::new(CoordinateState::RawAlignment),
                Some(&index),
            )
            .is_err()
        );
        Ok(())
    }
}
