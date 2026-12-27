//! Paired-end fragment conversion from aligned sequencing records.

use std::{
    cmp::Ordering,
    collections::HashMap,
    io::{Seek, Write},
    path::{Path, PathBuf},
};

use clap::{Args, ValueEnum};
use kira_bam::{BamReader, io::Record};
use noodles_sam::{
    Header,
    alignment::{record::data::field::Tag, record_buf::data::field::Value},
    header::record::value::map::read_group,
};

use crate::{
    Error, Hardware, Result, external_sort,
    fragment::{CoordinateState, Fragment, FragmentReader, buffered_input, valid_identifier},
};

/// Options for a single paired-end sequencing library.
#[derive(Clone, Debug)]
pub struct AlignmentOptions {
    /// SAM string tag containing the cell barcode.
    pub barcode_tag: String,
    /// Explicit cell label for a bulk library, in place of reading a barcode tag.
    pub bulk_barcode: Option<String>,
    /// Reference FASTA supplied to the CRAM decoder when needed.
    pub reference_fasta: Option<PathBuf>,
    /// Inclusive minimum MAPQ. Unavailable MAPQ is excluded at every threshold.
    pub min_mapq: u8,
    /// Apply the +4/-5 shift to the half-open alignment span.
    pub tn5_shift: bool,
    /// Discard a pair if either mate carries the SAM duplicate flag.
    pub exclude_marked_duplicates: bool,
    /// Inclusive minimum fragment length after the requested coordinate adjustment.
    pub min_length: u64,
    /// Inclusive maximum fragment length after the requested coordinate adjustment.
    pub max_length: u64,
    /// Maximum number of outstanding candidate templates. Exceeding it returns an error.
    pub max_pending_pairs: usize,
}

impl Default for AlignmentOptions {
    fn default() -> Self {
        Self {
            barcode_tag: "CB".into(),
            bulk_barcode: None,
            reference_fasta: None,
            min_mapq: 30,
            tn5_shift: false,
            exclude_marked_duplicates: false,
            min_length: 1,
            max_length: u64::MAX,
            max_pending_pairs: 1_000_000,
        }
    }
}

impl AlignmentOptions {
    pub fn coordinate_state(&self) -> CoordinateState {
        if self.tn5_shift {
            CoordinateState::Tn5Adjusted
        } else {
            CoordinateState::RawAlignment
        }
    }
}

/// How the mate barcode tags determine the fragment barcode.
#[derive(Clone, Copy, Debug, Default, ValueEnum)]
pub enum MateBarcodes {
    /// Accept one tag and require agreement when both mates have a tag.
    #[default]
    OneOrBoth,
    /// Require both mates to carry the same tag.
    Both,
}

/// Endpoint policy for terminal soft clipping.
#[derive(Clone, Copy, Debug, Default, ValueEnum)]
pub enum Clipping {
    /// Use the first and last aligned positions, excluding all clipping.
    #[default]
    Aligned,
    /// Extend the forward and reverse 5-prime endpoints by terminal soft clipping.
    Soft,
}

/// Allowed relative positions of the aligned mates, before clipping.
#[derive(Clone, Copy, Debug, Default, ValueEnum, PartialEq, Eq)]
pub enum PairGeometry {
    /// Require ordered starts and ends. Normal overlaps are accepted.
    #[default]
    Ordered,
    /// Also permit mates nested within their partner.
    Containment,
    /// Also permit overlapping mates extending past each other's 5-prime ends.
    Dovetail,
    /// Reject all overlapping mates.
    Disjoint,
}

const SORT_MEMORY: usize = 64 * 1024 * 1024;

/// Pairing and external fragment sort policies.
#[derive(Args, Clone, Debug)]
pub struct AlignmentPolicy {
    #[arg(long, value_enum, default_value = "ordered")]
    pub pair_geometry: PairGeometry,
    /// Also require the SAM proper-pair flag on both eligible mates.
    #[arg(long)]
    pub require_proper_pair: bool,
    /// Input is sorted lexicographically by QNAME, as with samtools sort -N.
    #[arg(long)]
    pub name_sorted: bool,
    /// Barcode tag requirement, ignored with an explicit bulk barcode.
    #[arg(long, value_enum, default_value = "one-or-both")]
    pub mate_barcodes: MateBarcodes,
    /// Fragment endpoint policy before Tn5 adjustment.
    #[arg(long, value_enum, default_value = "aligned")]
    pub clipping: Clipping,
    /// Approximate byte budget for each external fragment sorting run.
    #[arg(long, default_value_t = SORT_MEMORY)]
    pub alignment_sort_memory: usize,
    /// Optional TSV containing alignment and fragment counts.
    #[arg(long = "alignment-report")]
    pub report: Option<PathBuf>,
}

impl Default for AlignmentPolicy {
    fn default() -> Self {
        Self {
            pair_geometry: Default::default(),
            require_proper_pair: false,
            name_sorted: false,
            mate_barcodes: MateBarcodes::OneOrBoth,
            clipping: Clipping::Aligned,
            alignment_sort_memory: SORT_MEMORY,
            report: None,
        }
    }
}

/// Record filtering and pair resolution statistics.
/// Record filters are counted before mates are resolved. Flagged duplicate
/// pairs may also contribute to accepted pairs unless explicitly excluded.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct AlignmentReport {
    pub records: u64,
    pub non_primary_records: u64,
    pub unpaired_or_unmapped_records: u64,
    pub qc_failed_records: u64,
    pub low_or_unavailable_mapq_records: u64,
    pub chimeric_records: u64,
    pub orientation_filtered_pairs: u64,
    pub mate_filtered_pairs: u64,
    pub containment_filtered_pairs: u64,
    pub dovetail_filtered_pairs: u64,
    pub overlap_filtered_pairs: u64,
    pub outward_filtered_pairs: u64,
    pub inconsistent_pairs: u64,
    pub proper_pair_flag_filtered_pairs: u64,
    pub pairs_with_filtered_mates: u64,
    pub clipping_filtered_pairs: u64,
    pub missing_or_conflicting_barcodes: u64,
    pub missing_barcode_pairs: u64,
    pub conflicting_barcode_pairs: u64,
    pub duplicate_flagged_pairs: u64,
    pub duplicate_excluded_pairs: u64,
    pub length_filtered_pairs: u64,
    pub unmatched_records: u64,
    pub accepted_pairs: u64,
    pub unique_fragments: u64,
}

impl AlignmentReport {
    /// Write named counters in a machine-readable TSV.
    pub fn write_tsv(&self, mut writer: impl Write) -> Result<()> {
        writeln!(writer, "metric\tcount")?;
        for (name, count) in [
            ("records", self.records),
            ("non_primary_records", self.non_primary_records),
            (
                "unpaired_or_unmapped_records",
                self.unpaired_or_unmapped_records,
            ),
            ("qc_failed_records", self.qc_failed_records),
            (
                "low_or_unavailable_mapq_records",
                self.low_or_unavailable_mapq_records,
            ),
            ("chimeric_records", self.chimeric_records),
            (
                "orientation_filtered_pairs",
                self.orientation_filtered_pairs,
            ),
            ("mate_filtered_pairs", self.mate_filtered_pairs),
            (
                "containment_filtered_pairs",
                self.containment_filtered_pairs,
            ),
            ("dovetail_filtered_pairs", self.dovetail_filtered_pairs),
            ("overlap_filtered_pairs", self.overlap_filtered_pairs),
            ("outward_filtered_pairs", self.outward_filtered_pairs),
            ("inconsistent_pairs", self.inconsistent_pairs),
            (
                "proper_pair_flag_filtered_pairs",
                self.proper_pair_flag_filtered_pairs,
            ),
            ("pairs_with_filtered_mates", self.pairs_with_filtered_mates),
            ("clipping_filtered_pairs", self.clipping_filtered_pairs),
            (
                "missing_or_conflicting_barcodes",
                self.missing_or_conflicting_barcodes,
            ),
            ("missing_barcode_pairs", self.missing_barcode_pairs),
            ("conflicting_barcode_pairs", self.conflicting_barcode_pairs),
            ("duplicate_flagged_pairs", self.duplicate_flagged_pairs),
            ("duplicate_excluded_pairs", self.duplicate_excluded_pairs),
            ("length_filtered_pairs", self.length_filtered_pairs),
            ("unmatched_records", self.unmatched_records),
            ("accepted_pairs", self.accepted_pairs),
            ("unique_fragments", self.unique_fragments),
        ] {
            writeln!(writer, "{name}\t{count}")?;
        }
        writer.flush()?;
        Ok(())
    }
}

/// Convert records, returning one row per observed barcode and fragment coordinate pair.
///
/// The input represents one library. Mates join by read group and QNAME, and both
/// alignments must point to each other. Both forward and reverse 5′ ends use aligned
/// coordinates, with clipping excluded from the reference span. Marked duplicate
/// pairs contribute to read support by default.
pub fn read_alignments(path: &Path, options: &AlignmentOptions) -> Result<Vec<Fragment>> {
    read_alignments_with_report(path, options).map(|(fragments, _)| fragments)
}

/// Convert records and return filtering statistics.
pub fn read_alignments_with_report(
    path: &Path,
    options: &AlignmentOptions,
) -> Result<(Vec<Fragment>, AlignmentReport)> {
    // The collecting API stores its completed output before allocating the
    // returned vector. The streaming API can write the destination directly.
    let mut file = tempfile::tempfile()?;
    let report = write_alignments(path, options, &AlignmentPolicy::default(), &mut file)?;
    file.rewind()?;
    let fragments = FragmentReader::new(buffered_input(file)?)?.collect::<Result<_>>()?;
    Ok((fragments, report))
}

/// Write coordinate-sorted fragments with bounded runs and exact duplicate support.
///
/// The mate limit applies to the input order. A failure while writing the sorted
/// output can leave a partial result in the supplied writer.
pub fn write_alignments(
    path: &Path,
    options: &AlignmentOptions,
    policy: &AlignmentPolicy,
    writer: impl Write,
) -> Result<AlignmentReport> {
    Hardware::detect()?;
    let barcode_tag = parse_tag(&options.barcode_tag)?;
    if options.max_pending_pairs == 0
        || options.min_length == 0
        || options.max_length < options.min_length
    {
        return Err(invalid(
            "invalid alignment pairing or fragment length limit",
        ));
    }
    if let Some(barcode) = &options.bulk_barcode {
        validate_barcode(barcode)?;
    }

    let mut reader = BamReader::open_with_reference(path, options.reference_fasta.as_deref())
        .map_err(|error| {
            invalid(format!(
                "open alignment input {}: {error:#}",
                path.display()
            ))
        })?;
    let contigs = reader
        .header()
        .reference_sequences()
        .iter()
        .map(|(name, entry)| {
            let name = std::str::from_utf8(name.as_ref())
                .map_err(|_| invalid("alignment reference name is not UTF-8"))?;
            if !valid_identifier(name) || name.starts_with('#') {
                return Err(invalid(
                    "alignment reference name is invalid in a fragment table",
                ));
            }
            Ok((name.to_owned(), entry.length().get() as u64))
        })
        .collect::<Result<Vec<_>>>()?;
    let groups = read_groups(reader.header())?;

    let mut report = AlignmentReport::default();
    let mut record = Record::default();
    let mut pending = HashMap::new();
    let mut previous_name = Vec::new();
    let mut next_pair = || -> Result<Option<Fragment>> {
        while reader.read_record_buf(&mut record).map_err(|error| {
            invalid(format!(
                "decode alignment record {}: {error:#}",
                report.records + 1
            ))
        })? {
            report.records += 1;
            if policy.name_sorted {
                let name = record.name().map_or(b"*".as_slice(), |name| name.as_ref());
                match name.cmp(&previous_name) {
                    Ordering::Less => {
                        return Err(invalid("input is not lexicographically sorted by QNAME"));
                    }
                    Ordering::Greater => {
                        report.unmatched_records += unmatched(&mut pending);
                        previous_name.clear();
                        previous_name.extend_from_slice(name);
                    }
                    Ordering::Equal => {}
                }
            }
            let Some((key, current)) = candidate(
                &record,
                barcode_tag,
                options,
                &contigs,
                &groups,
                &mut report,
            )?
            else {
                continue;
            };
            if let Some(other) = pending.remove(&key) {
                match (current, other) {
                    (Primary::Eligible(a), Primary::Eligible(b)) => {
                        if let Some((contig, start, end, barcode)) =
                            resolve_pair(a, b, options, policy, &contigs, &mut report)
                        {
                            report.accepted_pairs += 1;
                            return Ok(Some(Fragment {
                                contig: contigs[contig].0.clone(),
                                start,
                                end,
                                barcode,
                                support: 1,
                                strand: None,
                            }));
                        }
                    }
                    _ => report.pairs_with_filtered_mates += 1,
                }
            } else {
                if pending.len() == options.max_pending_pairs {
                    return Err(invalid(format!(
                        "pairing exceeds the limit of {} outstanding templates; sort the input by read name or raise the limit",
                        options.max_pending_pairs
                    )));
                }
                pending.insert(key, current);
            }
        }
        report.unmatched_records += unmatched(&mut pending);
        Ok(None)
    };
    report.unique_fragments = external_sort::write_sorted_counted(
        std::iter::from_fn(|| next_pair().transpose()),
        writer,
        policy.alignment_sort_memory,
        None,
        true,
    )?;
    Ok(report)
}

fn unmatched(pending: &mut HashMap<TemplateKey, Primary>) -> u64 {
    pending
        .drain()
        .filter(|(_, entry)| matches!(entry, Primary::Eligible(_)))
        .count() as u64
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn parse_tag(value: &str) -> Result<Tag> {
    match value.as_bytes() {
        [a, b] if a.is_ascii_alphabetic() && b.is_ascii_alphanumeric() => Ok(Tag::new(*a, *b)),
        _ => Err(invalid("the barcode tag must match [A-Za-z][A-Za-z0-9]")),
    }
}

fn validate_barcode(barcode: &str) -> Result<()> {
    if barcode.is_empty() || barcode.bytes().any(|b| !b.is_ascii_graphic()) {
        return Err(invalid(
            "alignment barcode must contain printable non-whitespace ASCII",
        ));
    }
    Ok(())
}

fn string_tag(record: &Record, tag: Tag) -> Result<Option<&[u8]>> {
    match record.data().get(&tag) {
        None => Ok(None),
        Some(Value::String(value)) => Ok(Some(value.as_ref())),
        Some(_) => Err(invalid(format!(
            "alignment tag {tag:?} must be a SAM string (type Z)"
        ))),
    }
}

fn read_groups(header: &Header) -> Result<HashMap<Vec<u8>, usize>> {
    let mut library = None;
    let mut groups = HashMap::new();
    for (index, (id, entry)) in header.read_groups().iter().enumerate() {
        if header.read_groups().len() > 1 {
            let current = entry
                .other_fields()
                .get(&read_group::tag::LIBRARY)
                .filter(|value| !value.is_empty())
                .ok_or_else(|| {
                    invalid("multiple read groups require one shared @RG LB library identifier")
                })?;
            if library.is_some_and(|previous| previous != current) {
                return Err(invalid(
                    "convert each BAM library separately; @RG LB identifiers differ",
                ));
            }
            library = Some(current);
        }
        groups.insert(Vec::from(id.as_ref() as &[u8]), index);
    }
    Ok(groups)
}

type TemplateKey = (usize, Vec<u8>);

enum Primary {
    Eligible(Mate),
    Filtered,
}

fn template_key(record: &Record, groups: &HashMap<Vec<u8>, usize>) -> Result<TemplateKey> {
    let name = record
        .name()
        .ok_or_else(|| invalid("mapped paired alignment has no QNAME"))?;
    let group = match string_tag(record, Tag::READ_GROUP)? {
        Some(id) => *groups
            .get(id)
            .ok_or_else(|| invalid("alignment RG tag is missing from the header"))?,
        None if groups.len() <= 1 => 0,
        None => {
            return Err(invalid(
                "alignment RG tag is required when multiple read groups are declared",
            ));
        }
    };
    Ok((group, name.to_vec()))
}

struct Mate {
    contig: usize,
    start: u64,
    end: u64,
    mate_start: u64,
    soft_five_prime: u64,
    first: bool,
    reverse: bool,
    mate_reverse: bool,
    proper_pair: bool,
    duplicate: bool,
    barcode: Option<String>,
}

fn candidate(
    record: &Record,
    barcode_tag: Tag,
    options: &AlignmentOptions,
    contigs: &[(String, u64)],
    groups: &HashMap<Vec<u8>, usize>,
    report: &mut AlignmentReport,
) -> Result<Option<(TemplateKey, Primary)>> {
    let flags = record.flags();
    if flags.is_secondary() || flags.is_supplementary() {
        report.non_primary_records += 1;
        return Ok(None);
    }
    if !flags.is_segmented() || flags.is_unmapped() || flags.is_mate_unmapped() {
        report.unpaired_or_unmapped_records += 1;
        return Ok(None);
    }
    // A primary record that failed QC can still resolve the template's
    // identity. Keep a small marker if it arrived before the passing mate.
    let filtered = || {
        if flags.is_first_segment() == flags.is_last_segment() {
            return Ok(None);
        }
        Ok(template_key(record, groups)
            .ok()
            .map(|key| (key, Primary::Filtered)))
    };
    if flags.is_qc_fail() {
        report.qc_failed_records += 1;
        return filtered();
    }
    if !record
        .mapping_quality()
        .is_some_and(|quality| u8::from(quality) >= options.min_mapq)
    {
        report.low_or_unavailable_mapq_records += 1;
        return filtered();
    }

    let contig = record
        .reference_sequence_id()
        .ok_or_else(|| invalid("mapped alignment has no reference ID"))?;
    if record.mate_reference_sequence_id() != Some(contig)
        || record.data().get(&Tag::new(b'S', b'A')).is_some()
    {
        report.chimeric_records += 1;
        return filtered();
    }
    let (_, contig_length) = contigs
        .get(contig)
        .ok_or_else(|| invalid("alignment reference ID is outside its header dictionary"))?;
    let start = zero_based(record.alignment_start().map(usize::from))?;
    let mate_start = zero_based(record.mate_alignment_start().map(usize::from))?;
    let mut span = 0u64;
    let mut query_length = 0usize;
    for &op in record.cigar().as_ref() {
        let kind = op.kind();
        if op.is_empty() {
            return Err(invalid("alignment CIGAR contains a zero-length operation"));
        }
        if kind.consumes_reference() {
            span = span
                .checked_add(op.len() as u64)
                .ok_or_else(|| invalid("alignment span overflow"))?;
        }
        if kind.consumes_read() {
            query_length = query_length
                .checked_add(op.len())
                .ok_or_else(|| invalid("alignment query length overflow"))?;
        }
    }
    let end = start
        .checked_add(span)
        .ok_or_else(|| invalid("alignment end overflow"))?;
    if span == 0 || end > *contig_length || mate_start >= *contig_length {
        return Err(invalid(
            "alignment or mate position is outside its reference contig",
        ));
    }
    let sequence_length = record.sequence().len();
    let quality_length = record.quality_scores().len();
    if (sequence_length != 0 && sequence_length != query_length)
        || (quality_length != 0 && quality_length != sequence_length)
    {
        return Err(invalid(
            "alignment sequence or quality length is inconsistent with the CIGAR",
        ));
    }

    let barcode = if let Some(value) = &options.bulk_barcode {
        Some(value.clone())
    } else {
        string_tag(record, barcode_tag)?
            .map(|value| -> Result<String> {
                let value = std::str::from_utf8(value)
                    .map_err(|_| invalid("alignment barcode is not UTF-8"))?;
                validate_barcode(value)?;
                Ok(value.to_owned())
            })
            .transpose()?
    };
    if flags.is_first_segment() == flags.is_last_segment() {
        return Err(invalid(
            "paired alignment must identify exactly one of first and last segment",
        ));
    }
    let ops = record.cigar().as_ref();
    let soft_five_prime = if flags.is_reverse_complemented() {
        terminal_soft_clip(ops.iter().rev())
    } else {
        terminal_soft_clip(ops.iter())
    };
    Ok(Some((
        template_key(record, groups)?,
        Primary::Eligible(Mate {
            contig,
            start,
            end,
            mate_start,
            soft_five_prime,
            first: flags.is_first_segment(),
            reverse: flags.is_reverse_complemented(),
            mate_reverse: flags.is_mate_reverse_complemented(),
            proper_pair: flags.is_properly_segmented(),
            duplicate: flags.is_duplicate(),
            barcode,
        }),
    )))
}

fn terminal_soft_clip<'a>(
    ops: impl Iterator<Item = &'a noodles_sam::alignment::record::cigar::Op>,
) -> u64 {
    use noodles_sam::alignment::record::cigar::op::Kind;

    ops.take_while(|op| matches!(op.kind(), Kind::SoftClip | Kind::HardClip))
        .filter(|op| op.kind() == Kind::SoftClip)
        .map(|op| op.len() as u64)
        .sum()
}

fn zero_based(position: Option<usize>) -> Result<u64> {
    position
        .and_then(|value| value.checked_sub(1))
        .map(|value| value as u64)
        .ok_or_else(|| invalid("mapped paired alignment has a missing or zero position"))
}

fn resolve_pair(
    a: Mate,
    b: Mate,
    options: &AlignmentOptions,
    policy: &AlignmentPolicy,
    contigs: &[(String, u64)],
    report: &mut AlignmentReport,
) -> Option<(usize, u64, u64, String)> {
    let (forward, reverse) = if a.reverse { (b, a) } else { (a, b) };
    let rejection = if forward.first == reverse.first || forward.reverse || !reverse.reverse {
        Some(&mut report.orientation_filtered_pairs)
    } else if forward.contig != reverse.contig
        || forward.start != reverse.mate_start
        || reverse.start != forward.mate_start
        || !forward.mate_reverse
        || reverse.mate_reverse
    {
        Some(&mut report.mate_filtered_pairs)
    } else if forward.start >= reverse.end {
        Some(&mut report.outward_filtered_pairs)
    } else if forward.start > reverse.start && forward.end > reverse.end {
        (policy.pair_geometry != PairGeometry::Dovetail)
            .then_some(&mut report.dovetail_filtered_pairs)
    } else if forward.start > reverse.start || forward.end > reverse.end {
        matches!(
            policy.pair_geometry,
            PairGeometry::Ordered | PairGeometry::Disjoint
        )
        .then_some(&mut report.containment_filtered_pairs)
    } else {
        (policy.pair_geometry == PairGeometry::Disjoint && forward.end > reverse.start)
            .then_some(&mut report.overlap_filtered_pairs)
    };
    if let Some(counter) = rejection {
        *counter += 1;
        report.inconsistent_pairs += 1;
        return None;
    }
    if policy.require_proper_pair && !(forward.proper_pair && reverse.proper_pair) {
        report.proper_pair_flag_filtered_pairs += 1;
        return None;
    }

    let barcode = match (forward.barcode, reverse.barcode) {
        (Some(left), Some(right)) if left == right => left,
        (Some(_), Some(_)) => {
            report.conflicting_barcode_pairs += 1;
            report.missing_or_conflicting_barcodes += 1;
            return None;
        }
        (Some(one), None) | (None, Some(one))
            if matches!(policy.mate_barcodes, MateBarcodes::OneOrBoth) =>
        {
            one
        }
        _ => {
            report.missing_barcode_pairs += 1;
            report.missing_or_conflicting_barcodes += 1;
            return None;
        }
    };
    if forward.duplicate || reverse.duplicate {
        report.duplicate_flagged_pairs += 1;
        if options.exclude_marked_duplicates {
            report.duplicate_excluded_pairs += 1;
            return None;
        }
    }
    let (mut start, mut end) = (forward.start, reverse.end);
    if matches!(policy.clipping, Clipping::Soft) {
        let endpoints = start.checked_sub(forward.soft_five_prime).zip(
            end.checked_add(reverse.soft_five_prime)
                .filter(|&end| end <= contigs[forward.contig].1),
        );
        let Some((left, right)) = endpoints else {
            report.clipping_filtered_pairs += 1;
            return None;
        };
        (start, end) = (left, right);
    }
    // Only the strand-specific 5-prime ends define insertion sites.
    if options.tn5_shift {
        // The raw end is exclusive. Shifting it preserves the half-open BED convention.
        if end - start <= 9 {
            report.length_filtered_pairs += 1;
            return None;
        }
        start += 4;
        end -= 5;
    }
    if !(options.min_length..=options.max_length).contains(&(end - start)) {
        report.length_filtered_pairs += 1;
        return None;
    }
    Some((forward.contig, start, end, barcode))
}

#[cfg(test)]
mod tests {
    use std::fs;

    use kira_bam::{BamWriter, types::OutputFormat};

    use super::*;

    const HEADER: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n";
    const FIXTURE: &str = concat!(
        "a\t99\tchr1\t11\t30\t2S8M\t=\t31\t32\tAACCGGTATA\tIIIIIIIIII\tCB:Z:A-1\n",
        "b\t1123\tchr1\t11\t60\t2S8M\t=\t31\t32\tAACCGGTATA\tIIIIIIIIII\tCB:Z:A-1\n",
        "c\t99\tchr1\t11\t60\t2S8M\t=\t31\t32\tAACCGGTATA\tIIIIIIIIII\n",
        "d\t99\tchr1\t11\t60\t2S8M\t=\t31\t32\tAACCGGTATA\tIIIIIIIIII\tCB:Z:A-1\n",
        "e\t99\tchr1\t11\t255\t2S8M\t=\t31\t32\tAACCGGTATA\tIIIIIIIIII\tCB:Z:A-1\n",
        "a\t147\tchr1\t31\t30\t7M2D3M1H\t=\t11\t-32\tTTAATTCGCG\tIIIIIIIIII\tCB:Z:A-1\n",
        "b\t1171\tchr1\t31\t60\t7M2D3M1H\t=\t11\t-32\tTTAATTCGCG\tIIIIIIIIII\tCB:Z:A-1\n",
        "c\t147\tchr1\t31\t60\t7M2D3M1H\t=\t11\t-32\tTTAATTCGCG\tIIIIIIIIII\tCB:Z:B-1\n",
        "d\t147\tchr1\t31\t60\t7M2D3M1H\t=\t11\t-32\tTTAATTCGCG\tIIIIIIIIII\tCB:Z:B-1\n",
        "e\t147\tchr1\t31\t60\t7M2D3M1H\t=\t11\t-32\tTTAATTCGCG\tIIIIIIIIII\tCB:Z:A-1\n",
        "a\t403\tchr1\t41\t30\t10M\t=\t11\t0\tTTAATTCGCG\tIIIIIIIIII\tCB:Z:A-1\n",
    );

    fn write_sam(directory: &Path, text: &str) -> PathBuf {
        let file = directory.join("fixture.sam");
        fs::write(&file, format!("{HEADER}{text}")).unwrap();
        file
    }

    #[test]
    fn coordinate_sorted_sam_and_bam_share_a_fragment_oracle() {
        let directory = tempfile::tempdir().unwrap();
        let sam = write_sam(directory.path(), FIXTURE);
        let bam = directory.path().join("fixture.bam");

        let mut reader = BamReader::open(&sam).unwrap();
        let mut writer =
            BamWriter::create(Some(&bam), reader.header().clone(), OutputFormat::Bam).unwrap();
        writer.write_header().unwrap();
        let mut record = Record::default();
        while reader.read_record_buf(&mut record).unwrap() {
            writer.write_record_buf(&record).unwrap();
        }
        writer.finish().unwrap();

        // The forward POS is 11 (0-based start 10), and clipping consumes no reference.
        // The reverse POS is 31 (0-based start 30) and its 2D extends the end to 42.
        // +4/-5 produces [14, 37). Adjacent duplicate templates support A-1 twice.
        let expected = vec![
            Fragment {
                contig: "chr1".into(),
                start: 14,
                end: 37,
                barcode: "A-1".into(),
                support: 2,
                strand: None,
            },
            Fragment {
                contig: "chr1".into(),
                start: 14,
                end: 37,
                barcode: "B-1".into(),
                support: 1,
                strand: None,
            },
        ];
        let options = AlignmentOptions {
            tn5_shift: true,
            ..AlignmentOptions::default()
        };
        for path in [&sam, &bam] {
            let (fragments, report) = read_alignments_with_report(path, &options).unwrap();
            assert_eq!(fragments, expected);
            assert_eq!(
                report,
                AlignmentReport {
                    records: 11,
                    non_primary_records: 1,
                    low_or_unavailable_mapq_records: 1,
                    missing_or_conflicting_barcodes: 1,
                    duplicate_flagged_pairs: 1,
                    pairs_with_filtered_mates: 1,
                    conflicting_barcode_pairs: 1,
                    accepted_pairs: 3,
                    unique_fragments: 2,
                    ..AlignmentReport::default()
                }
            );
        }

        let options = AlignmentOptions {
            exclude_marked_duplicates: true,
            ..AlignmentOptions::default()
        };
        let fragments = read_alignments(&bam, &options).unwrap();
        assert_eq!(
            (fragments[0].start, fragments[0].end, fragments[0].support),
            (10, 42, 1)
        );
    }

    #[test]
    fn pending_pairs_limit_fails_instead_of_losing_a_mate() {
        let directory = tempfile::tempdir().unwrap();
        let sam = write_sam(directory.path(), FIXTURE);
        let options = AlignmentOptions {
            max_pending_pairs: 1,
            ..AlignmentOptions::default()
        };
        let error = read_alignments(&sam, &options).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("limit of 1 outstanding templates")
        );
    }

    #[test]
    fn short_adjusted_pair_and_disagreeing_mate_positions_are_filtered() {
        let directory = tempfile::tempdir().unwrap();
        let sam = write_sam(
            directory.path(),
            concat!(
                "short\t99\tchr1\t2\t60\t5M\t=\t5\t8\tAAAAA\tIIIII\n",
                "short\t147\tchr1\t5\t60\t5M\t=\t2\t-8\tTTTTT\tIIIII\n",
                "bad\t99\tchr1\t11\t60\t5M\t=\t31\t32\tAAAAA\tIIIII\n",
                "bad\t147\tchr1\t31\t60\t5M\t=\t12\t-32\tTTTTT\tIIIII\n",
            ),
        );
        let options = AlignmentOptions {
            bulk_barcode: Some("bulk".into()),
            tn5_shift: true,
            ..AlignmentOptions::default()
        };
        let (fragments, report) = read_alignments_with_report(&sam, &options).unwrap();
        assert!(fragments.is_empty());
        assert_eq!(report.inconsistent_pairs, 1);
        assert_eq!(report.length_filtered_pairs, 1);
    }

    #[test]
    fn rejects_multiple_library_names_under_one_output_namespace() {
        let directory = tempfile::tempdir().unwrap();
        let sam = write_sam(
            directory.path(),
            "@RG\tID:group1\tLB:first\n@RG\tID:group2\tLB:second\n",
        );
        let error = read_alignments(&sam, &AlignmentOptions::default()).unwrap_err();
        assert!(error.to_string().contains("library separately"));
    }
}
