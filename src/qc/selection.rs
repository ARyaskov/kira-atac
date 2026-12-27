use std::cmp::Ordering;
use std::collections::{BTreeMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufWriter, Write};
use std::path::{Path, PathBuf};

use clap::Args;

use super::{CellQc, QcReport};
use crate::fragment::{buffered_input, valid_identifier};
use crate::{Error, Result};

/// Cell selection method for a single fragment library.
#[derive(Args, Debug)]
pub struct CallingPolicy {
    /// Known background barcodes observed in this library.
    #[arg(
        long,
        required_unless_present_any = ["peak_count_split","cell_calibration"],
        conflicts_with = "peak_count_split"
    )]
    pub background_barcodes: Option<PathBuf>,
    /// Exploratory log peak-count separation without significance testing.
    #[arg(long)]
    pub peak_count_split: bool,
    /// Frozen count and FRiP thresholds fitted on another labelled library.
    #[arg(long, conflicts_with_all=["peak_count_split","background_barcodes"],requires="library")]
    pub cell_calibration: Option<PathBuf>,
    /// Identifier of the application library for a frozen calibration.
    #[arg(long, requires = "cell_calibration")]
    pub library: Option<String>,
    /// Minimum fragment-body FRiP for retention after calling.
    #[arg(long)]
    pub min_frip: Option<f64>,
    #[arg(long, requires = "background_barcodes")]
    pub cell_call_max_q: Option<f64>,
    #[arg(long, requires = "background_barcodes")]
    pub cell_call_depth_bins_per_octave: Option<u32>,
    #[arg(
        long,
        requires = "background_barcodes",
        conflicts_with = "cell_call_depth_bins_per_octave"
    )]
    pub cell_call_exact_depth: bool,
    #[arg(long, requires = "background_barcodes")]
    pub cell_call_beta_binomial_diagnostics: bool,
}

/// Retain only sufficient statistics for the fragment-body rank test.
/// No other QC filter or per-peak membership is computed in this path.
pub fn call_stream(
    fragments: impl Iterator<Item = Result<crate::fragment::Fragment>>,
    peaks: &[crate::matrix::Feature],
    sizes: &[(String, u64)],
    policy: &CallingPolicy,
    directory: &Path,
) -> Result<()> {
    call_stream_bounded(fragments, peaks, sizes, policy, directory, usize::MAX)
}

/// Limit the number of distinct observed barcodes before allocating new rows.
pub fn call_stream_bounded(
    fragments: impl Iterator<Item = Result<crate::fragment::Fragment>>,
    peaks: &[crate::matrix::Feature],
    sizes: &[(String, u64)],
    policy: &CallingPolicy,
    directory: &Path,
    max_cells: usize,
) -> Result<()> {
    let lengths = super::contig_lengths(sizes)?;
    let index = super::FeatureIndex::new(peaks)?;
    let mut observed = HashSet::new();
    let mut totals = std::collections::HashMap::<String, (u64, u64)>::new();
    for (ordinal, item) in fragments.enumerate() {
        crate::resources::checkpoint(ordinal)?;
        let fragment = item?;
        super::validate_fragment((&fragment).into())?;
        let Some((&name, &length)) = lengths.get_key_value(fragment.contig.as_str()) else {
            return Err(invalid("unknown fragment contig"));
        };
        if fragment.end > length {
            return Err(invalid("fragment exceeds reference length"));
        }
        observed.insert(name);
        let hit = index.overlaps(name, fragment.start, fragment.end);
        if totals.len() >= max_cells && !totals.contains_key(&fragment.barcode) {
            return Err(invalid("barcode count exceeds axis limit"));
        }
        let (depth, hits) = totals.entry(fragment.barcode).or_default();
        super::checked_add(depth, 1)?;
        super::checked_add(hits, u64::from(hit))?;
    }
    if !peaks.iter().any(|p| observed.contains(p.contig.as_str())) {
        return Err(invalid("no shared fragment and peak contigs"));
    }
    call_totals(totals, policy, directory)
}

/// Read fragment-body sufficient statistics, with one row per observed barcode.
pub fn call_summary(
    reader: impl BufRead,
    policy: &CallingPolicy,
    directory: &Path,
    max_cells: usize,
) -> Result<()> {
    let mut lines = reader.lines();
    if lines.next().transpose()?.as_deref() != Some("barcode\tfragments\tfragments_in_peaks") {
        return Err(invalid("invalid barcode count header"));
    }
    let mut totals = std::collections::HashMap::new();
    for (index, line) in lines.enumerate() {
        crate::resources::checkpoint(index)?;
        if index >= max_cells {
            return Err(invalid("barcode count exceeds axis limit"));
        }
        let line = line?;
        let mut row = line.split('\t');
        let name = row.next().unwrap_or_default();
        let parse = |field: Option<&str>| {
            field
                .and_then(|s| s.parse::<u64>().ok())
                .ok_or_else(|| invalid(format!("invalid count on line {}", index + 2)))
        };
        let depth = parse(row.next())?;
        let hits = parse(row.next())?;
        if !valid_identifier(name)
            || depth == 0
            || hits > depth
            || row.next().is_some()
            || totals.insert(name.to_owned(), (depth, hits)).is_some()
        {
            return Err(invalid(format!(
                "invalid or duplicate barcode counts on line {}",
                index + 2
            )));
        }
    }
    if totals.is_empty() {
        return Err(invalid("empty barcode counts"));
    }
    call_totals(totals, policy, directory)
}

fn call_totals(
    totals: std::collections::HashMap<String, (u64, u64)>,
    policy: &CallingPolicy,
    directory: &Path,
) -> Result<()> {
    let mut cells = Vec::with_capacity(totals.len());
    for (barcode, (depth, hits)) in totals {
        let mut row = super::CellAccumulator::new(&barcode, false, false, false, false).row;
        row.fragments = depth;
        row.fragments_in_peaks = Some(hits);
        cells.push(row);
    }
    cells.sort_unstable_by(|a, b| a.barcode.cmp(&b.barcode));
    let mut counts = writer(directory, "cells.tsv")?;
    writeln!(counts, "barcode\tfragments\tfragments_in_peaks")?;
    for cell in &cells {
        writeln!(
            counts,
            "{}\t{}\t{}",
            cell.barcode,
            cell.fragments,
            cell.fragments_in_peaks.unwrap()
        )?;
    }
    counts.flush()?;
    let report = QcReport {
        cells,
        tss_cohort_size: 0,
        tss_windows: None,
        profile: Default::default(),
        fragment_lengths: BTreeMap::new(),
        tss_profile: None,
    };
    let filters = CellFilters {
        background_barcodes: policy.background_barcodes.clone(),
        peak_count_split: policy.peak_count_split,
        cell_calibration: policy.cell_calibration.clone(),
        application_library: policy.library.clone(),
        min_frip: policy.min_frip,
        cell_call_max_q: policy.cell_call_max_q,
        cell_call_depth_bins_per_octave: policy.cell_call_depth_bins_per_octave,
        cell_call_exact_depth: policy.cell_call_exact_depth,
        cell_call_beta_binomial_diagnostics: policy.cell_call_beta_binomial_diagnostics,
        ..Default::default()
    };
    select(&report, &filters, 1, None, directory)?;
    Ok(())
}

/// Optional cell calling and QC policies for one library.
#[derive(Args, Debug, Default)]
pub struct CellFilters {
    /// Plain or gzip table with one externally called barcode per line.
    #[arg(long, conflicts_with = "background_barcodes")]
    pub cell_barcodes: Option<PathBuf>,
    /// Exploratory log peak-count separation without significance testing.
    #[arg(long, conflicts_with_all=["cell_barcodes","background_barcodes"])]
    pub peak_count_split: bool,
    /// Frozen count and FRiP thresholds fitted on another labelled library.
    #[arg(long,conflicts_with_all=["cell_barcodes","peak_count_split","background_barcodes"])]
    pub cell_calibration: Option<PathBuf>,
    /// Library identity supplied by the calling workflow.
    #[arg(skip)]
    pub application_library: Option<String>,
    /// Known background barcodes from this library for empirical FRiP cell calling.
    #[arg(long)]
    pub background_barcodes: Option<PathBuf>,
    /// Maximum Benjamini-Yekutieli adjusted p-value for empirical calls (default 0.05).
    #[arg(long, requires = "background_barcodes")]
    pub cell_call_max_q: Option<f64>,
    /// Number of equal-width depth bins per doubling of depth (default 1).
    #[arg(long, requires = "background_barcodes")]
    pub cell_call_depth_bins_per_octave: Option<u32>,
    /// Compare candidates only to controls with the same fragment depth.
    #[arg(
        long,
        requires = "background_barcodes",
        conflicts_with = "cell_call_depth_bins_per_octave"
    )]
    pub cell_call_exact_depth: bool,
    /// Summarize fitted background beta-binomial moments without changing calls.
    #[arg(long, requires = "background_barcodes")]
    pub cell_call_beta_binomial_diagnostics: bool,
    /// Minimum fragment-body FRiP on a 0 to 1 scale.
    #[arg(long)]
    pub min_frip: Option<f64>,
    /// Minimum insertion FRiP on a 0 to 1 scale (requires adjusted fragments).
    #[arg(long)]
    pub min_insertion_frip: Option<f64>,
    /// Maximum fraction of fragment rows overlapping the blacklist.
    #[arg(long, requires = "blacklist")]
    pub max_blacklist_fraction: Option<f64>,
    /// Literal contig names for mitochondrial fragment QC.
    #[arg(long, value_delimiter = ',')]
    pub mitochondrial_contigs: Vec<String>,
    /// Maximum fraction of fragment rows on mitochondrial contigs.
    #[arg(long, requires = "mitochondrial_contigs")]
    pub max_mitochondrial_fraction: Option<f64>,
    /// Maximum ratio of mononucleosome to short fragment rows.
    #[arg(long)]
    pub max_nucleosome_signal: Option<f64>,
    /// Plain or gzip list of barcodes flagged by an external doublet detection method.
    #[arg(long)]
    pub doublet_barcodes: Option<PathBuf>,
    /// Flag barcodes above this fragment depth as potential doublets.
    #[arg(long)]
    pub flag_doublets_above_fragments: Option<u64>,
    /// Exclude flagged barcodes from the matrix.
    #[arg(long)]
    pub exclude_doublets: bool,
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

/// Load a duplicate-free list of exact barcode identifiers.
pub fn read_barcode_list(path: &Path) -> Result<HashSet<String>> {
    let reader = buffered_input(File::open(path)?)?;
    let mut barcodes = HashSet::new();
    for (line, barcode) in reader.lines().enumerate() {
        let barcode = barcode?;
        if barcode.is_empty() {
            continue;
        }
        if !valid_identifier(&barcode) {
            return Err(invalid(format!(
                "invalid barcode at {} line {}",
                path.display(),
                line + 1
            )));
        }
        if !barcodes.insert(barcode) {
            return Err(invalid(format!(
                "duplicate barcode at {} line {}",
                path.display(),
                line + 1
            )));
        }
    }
    if barcodes.is_empty() {
        return Err(invalid(format!(
            "barcode list is empty: {}",
            path.display()
        )));
    }
    Ok(barcodes)
}

fn load_list(path: Option<&Path>) -> Result<Option<HashSet<String>>> {
    path.map(read_barcode_list).transpose()
}

fn validate(report: &QcReport, filters: &CellFilters, min_tss: Option<f64>) -> Result<()> {
    for (name, threshold) in [
        ("minimum FRiP", filters.min_frip),
        ("minimum insertion FRiP", filters.min_insertion_frip),
        ("maximum blacklist fraction", filters.max_blacklist_fraction),
        (
            "maximum mitochondrial fraction",
            filters.max_mitochondrial_fraction,
        ),
        ("maximum cell call q-value", filters.cell_call_max_q),
    ] {
        if threshold.is_some_and(|value| !(0.0..=1.0).contains(&value)) {
            return Err(invalid(format!("{name} must be finite and in [0, 1]")));
        }
    }
    for (name, threshold) in [
        ("minimum TSS enrichment", min_tss),
        ("maximum nucleosome signal", filters.max_nucleosome_signal),
    ] {
        if threshold.is_some_and(|value| !value.is_finite() || value < 0.0) {
            return Err(invalid(format!("{name} must be finite and nonnegative")));
        }
    }
    if [
        filters.cell_calibration.is_some(),
        filters.peak_count_split,
        filters.cell_barcodes.is_some(),
        filters.background_barcodes.is_some(),
    ]
    .into_iter()
    .filter(|&v| v)
    .count()
        > 1
    {
        return Err(invalid("choose only one barcode calling policy"));
    }
    if filters.cell_call_max_q.is_some() && filters.background_barcodes.is_none() {
        return Err(invalid(
            "a cell calling q-value requires background barcodes",
        ));
    }
    if filters.cell_call_depth_bins_per_octave == Some(0) {
        return Err(invalid("cell call depth bins per octave must be positive"));
    }
    if filters.cell_call_exact_depth && filters.cell_call_depth_bins_per_octave.is_some() {
        return Err(invalid("choose exact depth or bins per octave"));
    }
    if (filters.cell_call_exact_depth
        || filters.cell_call_depth_bins_per_octave.is_some()
        || filters.cell_call_beta_binomial_diagnostics)
        && filters.background_barcodes.is_none()
    {
        return Err(invalid(
            "cell call depth matching and diagnostics require background barcodes",
        ));
    }
    if filters.exclude_doublets
        && filters.doublet_barcodes.is_none()
        && filters.flag_doublets_above_fragments.is_none()
    {
        return Err(invalid(
            "doublet exclusion requires a barcode list or a depth flag",
        ));
    }
    if report.cells.iter().any(|cell| {
        (filters.cell_calibration.is_some()
            || filters.peak_count_split
            || filters.min_frip.is_some()
            || filters.background_barcodes.is_some())
            && cell.fragments_in_peaks.is_none()
    }) {
        return Err(invalid("fragment FRiP selection requires peak QC"));
    }
    if filters.min_insertion_frip.is_some()
        && report
            .cells
            .iter()
            .any(|cell| cell.insertions_in_peaks.is_none())
    {
        return Err(invalid(
            "insertion FRiP selection requires Tn5-adjusted fragments and peak QC",
        ));
    }
    if filters.max_blacklist_fraction.is_some()
        && report
            .cells
            .iter()
            .any(|cell| cell.fragments_in_blacklist.is_none())
    {
        return Err(invalid("blacklist selection requires blacklist QC"));
    }
    if filters.max_mitochondrial_fraction.is_some()
        && report
            .cells
            .iter()
            .any(|cell| cell.mitochondrial_fragments.is_none())
    {
        return Err(invalid(
            "mitochondrial selection requires mitochondrial contig QC",
        ));
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct Score {
    in_peaks: u64,
    fragments: u64,
}

impl Score {
    fn for_cell(cell: &CellQc) -> Option<Self> {
        let in_peaks = cell.fragments_in_peaks?;
        (cell.fragments > 0).then_some(Self {
            in_peaks,
            fragments: cell.fragments,
        })
    }

    fn cmp(&self, other: &Self) -> Ordering {
        (u128::from(self.in_peaks) * u128::from(other.fragments))
            .cmp(&(u128::from(other.in_peaks) * u128::from(self.fragments)))
    }

    fn depth_bin(self, bins_per_octave: Option<u32>) -> u64 {
        let Some(bins) = bins_per_octave else {
            return self.fragments;
        };
        let octave = self.fragments.ilog2();
        let lower = 1_u64 << octave;
        let subbin = u128::from(self.fragments - lower) * u128::from(bins) / u128::from(lower);
        u64::from(octave) * u64::from(bins) + subbin as u64
    }
}

#[derive(serde::Serialize)]
struct BetaBinomialMoments {
    usable_controls: usize,
    mean: Option<f64>,
    second_moment: Option<f64>,
    rho: Option<f64>,
    alpha: Option<f64>,
    beta: Option<f64>,
}

fn beta_binomial_moments(cells: &[CellQc], background: &HashSet<String>) -> BetaBinomialMoments {
    let mut usable_controls = 0;
    let mut first = 0.0;
    let mut second = 0.0;
    for score in cells
        .iter()
        .filter(|cell| background.contains(&cell.barcode))
        .filter_map(Score::for_cell)
        .filter(|score| score.fragments >= 2)
    {
        let (x, n) = (score.in_peaks as f64, score.fragments as f64);
        first += x / n;
        second += x * (x - 1.0) / (n * (n - 1.0));
        usable_controls += 1;
    }
    let observed = usable_controls > 0;
    let mean = first / usable_controls.max(1) as f64;
    let second_moment = second / usable_controls.max(1) as f64;
    let denominator = mean * (1.0 - mean);
    let rho = (usable_controls >= 2 && denominator > 0.0)
        .then(|| (second_moment - mean * mean) / denominator);
    let concentration = rho
        .filter(|&rho| rho > 0.0 && rho < 1.0)
        .map(|rho| (1.0 - rho) / rho)
        .filter(|value| value.is_finite());
    BetaBinomialMoments {
        usable_controls,
        mean: observed.then_some(mean),
        second_moment: observed.then_some(second_moment),
        rho,
        alpha: concentration.map(|scale| mean * scale),
        beta: concentration.map(|scale| (1.0 - mean) * scale),
    }
}

#[derive(Clone, Copy, Default)]
struct CallEvidence {
    background_count: usize,
    p: Option<f64>,
    q: Option<f64>,
}

struct CallCalibration {
    evidence: Vec<CallEvidence>,
    minimum_attainable_q: Option<f64>,
    testable: usize,
    optimistic_calls: usize,
}

fn background_evidence(
    cells: &[CellQc],
    background: &HashSet<String>,
    bins_per_octave: Option<u32>,
    threshold: f64,
) -> Result<CallCalibration> {
    let mut calibration = BTreeMap::<u64, Vec<Score>>::new();
    for cell in cells
        .iter()
        .filter(|cell| background.contains(&cell.barcode))
    {
        let score =
            Score::for_cell(cell).ok_or_else(|| invalid("background FRiP is unavailable"))?;
        calibration
            .entry(score.depth_bin(bins_per_octave))
            .or_default()
            .push(score);
    }
    if calibration.is_empty() {
        return Err(invalid(
            "no background barcodes were observed in this library",
        ));
    }
    for scores in calibration.values_mut() {
        scores.sort_unstable_by(Score::cmp);
    }

    let mut evidence = vec![CallEvidence::default(); cells.len()];
    let mut tests = Vec::new();
    let mut best_p = Vec::new();
    let mut attainable_ranks = BTreeMap::<usize, usize>::new();
    for (index, cell) in cells.iter().enumerate() {
        if background.contains(&cell.barcode) {
            continue;
        }
        if let Some(score) = Score::for_cell(cell)
            && let Some(scores) = calibration.get(&score.depth_bin(bins_per_octave))
        {
            // Even a perfect FRiP ties controls with every fragment in peaks.
            let below_one = scores.partition_point(|s| s.in_peaks < s.fragments);
            best_p.push((1 + scores.len() - below_one) as f64 / (1 + scores.len()) as f64);
            let lower = scores.partition_point(|control| control.cmp(&score).is_lt());
            evidence[index] = CallEvidence {
                background_count: scores.len(),
                p: Some((1 + scores.len() - lower) as f64 / (1 + scores.len()) as f64),
                q: None,
            };
        }
        tests.push((index, evidence[index].p.unwrap_or(1.0)));
        *attainable_ranks
            .entry(evidence[index].background_count)
            .or_default() += 1;
    }

    tests.sort_unstable_by(|a, b| a.1.total_cmp(&b.1));
    let m = tests.len();
    let harmonic = (1..=m).map(|k| 1.0 / k as f64).sum::<f64>();
    let mut attainable_rank = 0;
    let mut minimum_attainable_q = None::<f64>;
    // Rank the smallest possible p-values in the same BY universe. Candidate
    // p-values have floors 1 / (B + 1); untestable candidates count as p = 1.
    for (controls, candidates) in attainable_ranks.into_iter().rev() {
        attainable_rank += candidates;
        if controls != 0 {
            let q =
                (m as f64 * harmonic / (attainable_rank as f64 * (1.0 + controls as f64))).min(1.0);
            minimum_attainable_q = Some(minimum_attainable_q.map_or(q, |best| best.min(q)));
        }
    }
    let mut adjusted = 1.0_f64;
    for (rank, (index, p)) in tests.into_iter().enumerate().rev() {
        adjusted = adjusted.min(p * m as f64 * harmonic / (rank + 1) as f64);
        if evidence[index].p.is_some() {
            evidence[index].q = Some(adjusted);
        }
    }
    // BY step-up over the same family. Unmatched candidates have p=1 and
    // remain unavailable, even if the user explicitly sets the threshold to 1.
    best_p.sort_unstable_by(f64::total_cmp);
    let optimistic_calls = best_p
        .iter()
        .enumerate()
        .rev()
        .find_map(|(i, p)| {
            ((p * m as f64 * harmonic / (i + 1) as f64).min(1.) <= threshold).then_some(i + 1)
        })
        .unwrap_or(0);
    Ok(CallCalibration {
        testable: best_p.len(),
        optimistic_calls,
        evidence,
        minimum_attainable_q,
    })
}

fn check_metric(
    reasons: &mut Vec<&'static str>,
    threshold: Option<f64>,
    value: Option<f64>,
    passes: impl FnOnce(f64, f64) -> bool,
    excluded: &'static str,
    unavailable: &'static str,
) {
    if let Some(threshold) = threshold {
        match value {
            Some(value) if passes(value, threshold) => {}
            Some(_) => reasons.push(excluded),
            None => reasons.push(unavailable),
        }
    }
}

fn add_qc_reasons(
    reasons: &mut Vec<&'static str>,
    cell: &CellQc,
    filters: &CellFilters,
    min_fragments: u64,
    min_tss: Option<f64>,
) {
    if cell.fragments < min_fragments {
        reasons.push("below_minimum_fragments");
    }
    check_metric(
        reasons,
        min_tss,
        cell.tss_enrichment,
        |x, limit| x >= limit,
        "below_minimum_tss_enrichment",
        "unavailable_tss_enrichment",
    );
    check_metric(
        reasons,
        filters.min_frip,
        cell.fragment_frip(),
        |x, limit| x >= limit,
        "below_minimum_frip",
        "unavailable_frip",
    );
    check_metric(
        reasons,
        filters.min_insertion_frip,
        cell.insertion_frip(),
        |x, limit| x >= limit,
        "below_minimum_insertion_frip",
        "unavailable_insertion_frip",
    );
    check_metric(
        reasons,
        filters.max_blacklist_fraction,
        cell.blacklist_fraction(),
        |x, limit| x <= limit,
        "above_maximum_blacklist_fraction",
        "unavailable_blacklist_fraction",
    );
    check_metric(
        reasons,
        filters.max_mitochondrial_fraction,
        cell.mitochondrial_fraction(),
        |x, limit| x <= limit,
        "above_maximum_mitochondrial_fraction",
        "unavailable_mitochondrial_fraction",
    );
    check_metric(
        reasons,
        filters.max_nucleosome_signal,
        cell.nucleosome_signal(),
        |x, limit| x <= limit,
        "above_maximum_nucleosome_signal",
        "unavailable_nucleosome_signal",
    );
}

fn writer(directory: &Path, name: &str) -> Result<BufWriter<File>> {
    Ok(BufWriter::new(File::create_new(directory.join(name))?))
}

fn tsv(value: Option<impl ToString>) -> String {
    value.map_or_else(|| "NA".to_owned(), |item| item.to_string())
}

fn json(value: Option<impl ToString>) -> String {
    value.map_or_else(|| "null".to_owned(), |item| item.to_string())
}

/// Write the selection reports into a new output directory prepared by the caller.
pub fn select(
    report: &QcReport,
    filters: &CellFilters,
    min_fragments: u64,
    min_tss_enrichment: Option<f64>,
    directory: &Path,
) -> Result<HashSet<String>> {
    validate(report, filters, min_tss_enrichment)?;
    let whitelist = load_list(filters.cell_barcodes.as_deref())?;
    let background = load_list(filters.background_barcodes.as_deref())?;
    let doublets = load_list(filters.doublet_barcodes.as_deref())?;
    let called_threshold = background
        .as_ref()
        .map(|_| filters.cell_call_max_q.unwrap_or(0.05));
    let bins_per_octave = if filters.cell_call_exact_depth {
        None
    } else {
        Some(filters.cell_call_depth_bins_per_octave.unwrap_or(1))
    };
    let calibration = background
        .as_ref()
        .map(|list| {
            background_evidence(
                &report.cells,
                list,
                bins_per_octave,
                filters.cell_call_max_q.unwrap_or(0.05),
            )
        })
        .transpose()?;
    let minimum_attainable_q = calibration
        .as_ref()
        .and_then(|result| result.minimum_attainable_q);
    if let Some(threshold) = called_threshold {
        match minimum_attainable_q {
            Some(floor) if floor > threshold => eprintln!(
                "warning: empirical cell calling cannot reach q <= {threshold} with these controls (minimum attainable q: {floor})"
            ),
            None => eprintln!("warning: no cell candidates have depth-matched background controls"),
            _ => {}
        }
    }
    let moments = if filters.cell_call_beta_binomial_diagnostics {
        background
            .as_ref()
            .map(|controls| beta_binomial_moments(&report.cells, controls))
    } else {
        None
    };
    let moments = serde_json::to_string(&moments).map_err(|error| {
        invalid(format!(
            "could not serialize background diagnostics: {error}"
        ))
    })?;
    let split = filters
        .peak_count_split
        .then(|| super::peak_split::fit(&report.cells))
        .transpose()?;
    if split.is_some() {
        eprintln!(
            "warning: exploratory peak-count calls have no FDR guarantee; validate against independent cell and background labels"
        );
    }
    let frozen = filters
        .cell_calibration
        .as_deref()
        .map(|path| super::calibrated::Model::load(path, filters.application_library.as_deref()))
        .transpose()?;
    if frozen.is_some() {
        eprintln!("warning: frozen cell thresholds do not guarantee target-library FDR");
    }
    let calling =
        frozen.is_some() || split.is_some() || whitelist.is_some() || calibration.is_some();
    let doublet_detection = doublets.is_some() || filters.flag_doublets_above_fragments.is_some();
    let present = |list: &Option<HashSet<String>>| {
        list.as_ref().map(|entries| {
            report
                .cells
                .iter()
                .filter(|cell| entries.contains(&cell.barcode))
                .count()
        })
    };
    let whitelist_observed = present(&whitelist);
    if whitelist_observed == Some(0) {
        return Err(invalid(
            "no externally called barcodes were observed in this library",
        ));
    }
    let background_observed = present(&background);
    let doublet_list_observed = present(&doublets);

    let mut legacy = writer(directory, "filtering_reasons.tsv")?;
    let mut decisions = writer(directory, "barcode_decisions.tsv")?;
    writeln!(legacy, "barcode\tstatus")?;
    writeln!(
        decisions,
        "barcode\tcalled_cell\tretained\tpotential_doublet\tdoublet_reasons\tbackground_barcodes_in_depth_bin\tcall_p_value\tcall_q_value\texclusion_reasons"
    )?;
    let mut retained = HashSet::new();
    let mut called_cells = 0;
    let mut flagged_doublets = 0;
    let mut reasons = Vec::new();
    for (index, cell) in report.cells.iter().enumerate() {
        reasons.clear();
        add_qc_reasons(
            &mut reasons,
            cell,
            filters,
            min_fragments,
            min_tss_enrichment,
        );
        let criterion = calibration.as_ref().map(|result| result.evidence[index]);
        let called = if let Some(model) = &frozen {
            let positive = model.accepts(cell);
            if !positive {
                reasons.push("below_calibrated_threshold");
            }
            Some(positive)
        } else if let Some(split) = &split {
            let positive = cell.fragments_in_peaks.is_some_and(|k| k >= split.minimum);
            if !positive {
                reasons.push("below_peak_count_split");
            }
            Some(positive)
        } else if let Some(entries) = &whitelist {
            let called = entries.contains(&cell.barcode);
            if !called {
                reasons.push("not_in_called_barcodes");
            }
            Some(called)
        } else if let (Some(criterion), Some(threshold), Some(background)) =
            (criterion, called_threshold, &background)
        {
            if background.contains(&cell.barcode) {
                reasons.push("known_background_barcode");
                Some(false)
            } else if let Some(q) = criterion.q {
                if q <= threshold {
                    Some(true)
                } else {
                    reasons.push("below_cell_call_significance");
                    Some(false)
                }
            } else {
                reasons.push("unavailable_depth_matched_background");
                None
            }
        } else {
            None
        };
        called_cells += usize::from(called == Some(true));

        let external = doublets
            .as_ref()
            .is_some_and(|list| list.contains(&cell.barcode));
        let depth = filters
            .flag_doublets_above_fragments
            .is_some_and(|max| cell.fragments > max);
        let flagged = external || depth;
        flagged_doublets += usize::from(flagged);
        if flagged && filters.exclude_doublets {
            reasons.push("potential_doublet");
        }
        let doublet_reasons = match (external, depth) {
            (true, true) => "external_list;high_fragment_depth",
            (true, false) => "external_list",
            (false, true) => "high_fragment_depth",
            (false, false) => "NA",
        };
        let keep = reasons.is_empty();
        if keep {
            retained.insert(cell.barcode.clone());
        }
        writeln!(
            legacy,
            "{}\t{}",
            cell.barcode,
            reasons.first().copied().unwrap_or("retained")
        )?;
        writeln!(
            decisions,
            "{}\t{}\t{keep}\t{}\t{doublet_reasons}\t{}\t{}\t{}\t{}",
            cell.barcode,
            tsv(called),
            tsv(doublet_detection.then_some(flagged)),
            tsv(criterion.map(|score| score.background_count)),
            tsv(criterion.and_then(|score| score.p)),
            tsv(criterion.and_then(|score| score.q)),
            if keep {
                "NA".to_owned()
            } else {
                reasons.join(";")
            },
        )?;
    }
    legacy.flush()?;
    decisions.flush()?;

    if let Some(calibration) = &calibration
        && called_cells == 0
        && calibration.testable > 0
    {
        eprintln!(
            "warning: zero empirical calls among {} testable barcodes. At most {} could pass with FRiP 1 under these controls. Check background coverage before interpreting an empty result.",
            calibration.testable, calibration.optimistic_calls
        );
    }
    let mut summary = writer(directory, "cell_selection.json")?;
    let method = if frozen.is_some() {
        "frozen_peak_thresholds"
    } else if split.is_some() {
        "log_peak_count_split"
    } else if whitelist.is_some() {
        "external_barcodes"
    } else if background.is_some() {
        "depth_stratified_empirical_frip"
    } else {
        "none"
    };
    let unmatched = |entries: &Option<HashSet<String>>, observed: Option<usize>| {
        entries
            .as_ref()
            .zip(observed)
            .map(|(entries, seen)| entries.len() - seen)
    };
    let fields = [
        ("calling_method", format!(r#""{method}""#)),
        (
            "peak_count_split",
            serde_json::to_string(&split).map_err(|e| invalid(e.to_string()))?,
        ),
        ("cell_calibration",serde_json::to_string(&frozen.as_ref().map(|m|serde_json::json!({"model":m,"application_library":filters.application_library}))).map_err(|e|invalid(e.to_string()))?),
        ("observed_barcodes", report.cells.len().to_string()),
        ("called_cells", json(calling.then_some(called_cells))),
        ("retained_barcodes", retained.len().to_string()),
        (
            "potential_doublets",
            json(doublet_detection.then_some(flagged_doublets)),
        ),
        (
            "unmatched_called_barcodes",
            json(unmatched(&whitelist, whitelist_observed)),
        ),
        ("background_barcodes_observed", json(background_observed)),
        (
            "unmatched_background_barcodes",
            json(unmatched(&background, background_observed)),
        ),
        (
            "unmatched_doublet_barcodes",
            json(unmatched(&doublets, doublet_list_observed)),
        ),
        ("cell_call_max_q", json(called_threshold)),
        ("background_beta_binomial_moments", moments),
        ("cell_call_minimum_attainable_q", json(minimum_attainable_q)),
        (
            "cell_call_testable_barcodes",
            json(calibration.as_ref().map(|c| c.testable)),
        ),
        (
            "cell_call_optimistic_upper_bound",
            json(calibration.as_ref().map(|c| c.optimistic_calls)),
        ),
        (
            "cell_call_depth_bins_per_octave",
            json(called_threshold.and(bins_per_octave)),
        ),
        (
            "cell_call_exact_depth",
            json(called_threshold.map(|_| filters.cell_call_exact_depth)),
        ),
        ("min_fragments", min_fragments.to_string()),
        ("min_tss_enrichment", json(min_tss_enrichment)),
        ("min_frip", json(filters.min_frip)),
        ("min_insertion_frip", json(filters.min_insertion_frip)),
        (
            "max_blacklist_fraction",
            json(filters.max_blacklist_fraction),
        ),
        (
            "max_mitochondrial_fraction",
            json(filters.max_mitochondrial_fraction),
        ),
        ("max_nucleosome_signal", json(filters.max_nucleosome_signal)),
        (
            "flag_doublets_above_fragments",
            json(filters.flag_doublets_above_fragments),
        ),
        ("exclude_doublets", filters.exclude_doublets.to_string()),
    ];
    writeln!(summary, "{{")?;
    for (index, (name, value)) in fields.iter().enumerate() {
        let separator = if index + 1 == fields.len() { "" } else { "," };
        writeln!(summary, r#"  "{name}": {value}{separator}"#)?;
    }
    writeln!(summary, "}}")?;
    summary.flush()?;
    Ok(retained)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::qc::CellAccumulator;

    #[test]
    fn empirical_p_values_are_super_uniform_when_the_query_rank_is_exchangeable() -> Result<()> {
        let cells: Vec<_> = [0, 1, 2, 2, 3, 4]
            .into_iter()
            .enumerate()
            .map(|(index, in_peaks)| {
                let mut row =
                    CellAccumulator::new(&format!("cell-{index}"), false, true, false, false).row;
                row.fragments = 4;
                row.fragments_in_peaks = Some(in_peaks);
                row
            })
            .collect();
        let background_names: HashSet<_> = cells.iter().map(|cell| cell.barcode.clone()).collect();
        let p_values = cells
            .iter()
            .enumerate()
            .map(|(index, candidate)| {
                let mut background = background_names.clone();
                background.remove(&candidate.barcode);
                Ok(
                    background_evidence(&cells, &background, Some(1), 0.05)?.evidence[index]
                        .p
                        .unwrap(),
                )
            })
            .collect::<Result<Vec<_>>>()?;
        let upper_ranks = [6, 5, 4, 4, 2, 1];
        let n = cells.len() as f64;
        for (p, rank) in p_values.iter().zip(upper_ranks) {
            assert_eq!(*p, f64::from(rank) / n);
        }
        for rank in 1..=cells.len() {
            let level = rank as f64 / n;
            let rejection_count = p_values.iter().filter(|&&p| p <= level).count();
            assert!(rejection_count <= rank);
        }
        Ok(())
    }
}
