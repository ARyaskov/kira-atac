//! Sparse run-length coverage tracks and unions of genomic peak intervals.

use std::{collections::BTreeMap, io::Write};

use crate::{
    Error, Result,
    cache::FragmentRef,
    fragment::{CoordinateState, valid_identifier},
    matrix::Feature,
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum CoverageMode {
    /// One observation on every base of the half-open fragment body.
    Fragment,
    /// One observation at each of the first and last represented bases.
    Insertion,
}

#[derive(Clone, Copy, Debug)]
pub struct CoverageOptions {
    pub mode: CoverageMode,
    pub coordinates: CoordinateState,
    pub weight_by_support: bool,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct CoverageSegment<'a> {
    pub contig: &'a str,
    pub start: u64,
    pub end: u64,
    pub depth: u64,
}

#[derive(Default)]
struct Event {
    starts: u64,
    ends: u64,
}

fn add_depth(depth: u64, count: u64) -> Result<u64> {
    depth
        .checked_add(count)
        .ok_or_else(|| Error::Invalid("coverage depth exceeds the supported integer range".into()))
}

fn add_range(events: &mut BTreeMap<u64, Event>, start: u64, end: u64, weight: u64) -> Result<()> {
    let opening = events.entry(start).or_default();
    opening.starts = add_depth(opening.starts, weight)?;
    let closing = events.entry(end).or_default();
    closing.ends = add_depth(closing.ends, weight)?;
    Ok(())
}

fn valid_span(contig: &str, start: u64, end: u64) -> bool {
    start < end && valid_identifier(contig) && !contig.starts_with('#')
}

/// Build a sparse positive-depth track in lexical contig order.
///
/// Every input row contributes once, or contributes its reported support when
/// weighting is enabled. Event storage scales with the number of distinct
/// boundaries, irrespective of contig lengths. Deduplicate beforehand if
/// several input rows describe the same underlying fragment.
pub fn build<'a>(
    fragments: impl IntoIterator<Item = FragmentRef<'a>>,
    options: CoverageOptions,
) -> Result<Vec<CoverageSegment<'a>>> {
    if options.mode == CoverageMode::Insertion
        && options.coordinates != CoordinateState::Tn5Adjusted
    {
        return Err(Error::Invalid(
            "insertion coverage requires Tn5-adjusted coordinates".into(),
        ));
    }

    let mut contigs = BTreeMap::<&str, BTreeMap<u64, Event>>::new();
    for fragment in fragments {
        if !valid_span(fragment.contig, fragment.start, fragment.end) || fragment.support == 0 {
            return Err(Error::Invalid("invalid fragment in coverage input".into()));
        }
        let weight = if options.weight_by_support {
            fragment.support
        } else {
            1
        };
        let events = contigs.entry(fragment.contig).or_default();
        match options.mode {
            CoverageMode::Fragment => add_range(events, fragment.start, fragment.end, weight)?,
            CoverageMode::Insertion => {
                add_range(events, fragment.start, fragment.start + 1, weight)?;
                add_range(events, fragment.end - 1, fragment.end, weight)?;
            }
        }
    }

    let mut output = Vec::new();
    for (contig, events) in contigs {
        let mut depth = 0u64;
        let mut start = 0;
        for (position, event) in events {
            let remaining = depth
                .checked_sub(event.ends)
                .ok_or_else(|| Error::Invalid("invalid closing coverage event".into()))?;
            let next = add_depth(remaining, event.starts)?;
            if next == depth {
                continue;
            }
            if depth > 0 {
                output.push(CoverageSegment {
                    contig,
                    start,
                    end: position,
                    depth,
                });
            }
            (start, depth) = (position, next);
        }
    }
    Ok(output)
}

/// Emit a cache track as soon as the next sorted start rules out further events.
pub fn write_cache(
    cache: &crate::cache::Cache,
    options: CoverageOptions,
    writer: impl Write,
) -> Result<()> {
    if options.coordinates != cache.metadata().coordinate_state {
        return Err(Error::Invalid(
            "coverage coordinates disagree with cache".into(),
        ));
    }
    sweep(cache.fragments(), options, writer)
}

fn sweep<'a>(
    fragments: impl Iterator<Item = FragmentRef<'a>>,
    options: CoverageOptions,
    mut writer: impl Write,
) -> Result<()> {
    if options.mode == CoverageMode::Insertion
        && options.coordinates != CoordinateState::Tn5Adjusted
    {
        return Err(Error::Invalid(
            "insertion coverage requires Tn5-adjusted coordinates".into(),
        ));
    }
    let mut rows = fragments.peekable();
    while let Some(first) = rows.peek() {
        let contig = first.contig;
        let mut events = BTreeMap::<u64, Event>::new();
        let (mut start, mut depth) = (0, 0u64);
        loop {
            let next = rows.peek().filter(|f| f.contig == contig);
            if let Some(f) = next
                && events
                    .first_key_value()
                    .is_none_or(|(&pos, _)| pos >= f.start)
            {
                let w = if options.weight_by_support {
                    f.support
                } else {
                    1
                };
                match options.mode {
                    CoverageMode::Fragment => add_range(&mut events, f.start, f.end, w)?,
                    CoverageMode::Insertion => {
                        add_range(&mut events, f.start, f.start + 1, w)?;
                        add_range(&mut events, f.end - 1, f.end, w)?;
                    }
                }
                rows.next();
                continue;
            }
            let Some((end, e)) = events.pop_first() else {
                break;
            };
            let new = add_depth(
                depth
                    .checked_sub(e.ends)
                    .ok_or_else(|| Error::Invalid("invalid closing coverage event".into()))?,
                e.starts,
            )?;
            if new != depth {
                if depth > 0 {
                    writeln!(writer, "{contig}\t{start}\t{end}\t{depth}")?;
                }
                (start, depth) = (end, new);
            }
        }
    }
    writer.flush()?;
    Ok(())
}

/// Write a positive-depth bedGraph track without display metadata or a header.
pub fn write_bedgraph(segments: &[CoverageSegment<'_>], mut writer: impl Write) -> Result<()> {
    let mut previous: Option<(&str, u64)> = None;
    for segment in segments {
        if !valid_span(segment.contig, segment.start, segment.end)
            || segment.depth == 0
            || previous.is_some_and(|(contig, end)| (contig, end) > (segment.contig, segment.start))
        {
            return Err(Error::Invalid(
                "bedGraph segments must be ordered, disjoint, nonempty and positive".into(),
            ));
        }
        writeln!(
            writer,
            "{}\t{}\t{}\t{}",
            segment.contig, segment.start, segment.end, segment.depth
        )?;
        previous = Some((segment.contig, segment.end));
    }
    Ok(())
}

/// Union peaks by contig. The allowed gap is inclusive, so zero joins adjacent peaks.
pub fn unify_peaks(features: &[Feature], max_gap: u64) -> Result<Vec<Feature>> {
    let mut ordered = Vec::with_capacity(features.len());
    for feature in features {
        if !valid_span(&feature.contig, feature.start, feature.end) {
            return Err(Error::Invalid(format!(
                "invalid peak interval for {}",
                feature.id
            )));
        }
        ordered.push((feature.contig.as_str(), feature.start, feature.end));
    }
    ordered.sort_unstable();

    let mut merged = Vec::<(&str, u64, u64)>::new();
    for (contig, start, end) in ordered {
        if let Some(last) = merged.last_mut()
            && contig == last.0
            && start.saturating_sub(last.2) <= max_gap
        {
            last.2 = last.2.max(end);
        } else {
            merged.push((contig, start, end));
        }
    }
    Ok(merged
        .into_iter()
        .map(|(contig, start, end)| Feature {
            id: format!("{contig}:{start}-{end}"),
            contig: contig.into(),
            start,
            end,
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fragment(contig: &str, start: u64, end: u64, support: u64) -> FragmentRef<'_> {
        FragmentRef {
            contig,
            start,
            end,
            barcode: "A-1",
            support,
            strand: None,
        }
    }

    #[test]
    fn sweep_matches_nested_and_touching_tracks() {
        let rows = [
            fragment("a", 0, 10, 2),
            fragment("a", 0, 1, 3),
            fragment("a", 1, 5, 3),
            fragment("a", 4, 5, 1),
            fragment("b", 0, 1, 2),
        ];
        for mode in [CoverageMode::Fragment, CoverageMode::Insertion] {
            for weight_by_support in [true, false] {
                let opts = CoverageOptions {
                    mode,
                    weight_by_support,
                    coordinates: CoordinateState::Tn5Adjusted,
                };
                let (mut expected, mut actual) = (Vec::new(), Vec::new());
                write_bedgraph(&build(rows, opts).unwrap(), &mut expected).unwrap();
                sweep(rows.into_iter(), opts, &mut actual).unwrap();
                assert_eq!(actual, expected);
            }
        }
    }

    #[test]
    fn weighted_body_coverage_combines_simultaneous_ends_and_starts() {
        let fragments = [
            fragment("chr2", 4, 5, 1),
            fragment("chr1", 3, 5, 2),
            fragment("chr1", 4, 7, 1),
            fragment("chr1", 5, 6, 2),
            fragment("chr1", 10, 11, 1),
        ];
        let segments = build(
            fragments,
            CoverageOptions {
                mode: CoverageMode::Fragment,
                coordinates: CoordinateState::Unknown,
                weight_by_support: true,
            },
        )
        .unwrap();
        let mut output = Vec::new();
        write_bedgraph(&segments, &mut output).unwrap();
        assert_eq!(
            output,
            b"chr1\t3\t4\t2\nchr1\t4\t6\t3\nchr1\t6\t7\t1\nchr1\t10\t11\t1\nchr2\t4\t5\t1\n"
        );
    }

    #[test]
    fn insertion_coverage_counts_two_events_for_a_single_base_fragment() {
        let fragments = [fragment("chr1", 1, 8, 100), fragment("chr1", 7, 8, 200)];
        let mut options = CoverageOptions {
            mode: CoverageMode::Insertion,
            coordinates: CoordinateState::Unknown,
            weight_by_support: false,
        };
        assert!(build(fragments, options).is_err());
        options.coordinates = CoordinateState::Tn5Adjusted;
        let segments = build(fragments, options).unwrap();
        assert_eq!(
            segments
                .iter()
                .map(|s| (s.start, s.end, s.depth))
                .collect::<Vec<_>>(),
            [(1, 2, 1), (7, 8, 3)]
        );
    }

    #[test]
    fn weighted_overlap_overflow_is_an_error_at_the_contributing_position() {
        let fragments = [fragment("chr1", 0, 2, u64::MAX), fragment("chr1", 1, 3, 1)];
        let options = CoverageOptions {
            mode: CoverageMode::Fragment,
            coordinates: CoordinateState::RawAlignment,
            weight_by_support: true,
        };
        assert!(build(fragments, options).is_err());

        let touching = [
            fragment("chr1", 0, 1, u64::MAX),
            fragment("chr1", 1, 2, u64::MAX),
        ];
        assert_eq!(
            build(touching, options).unwrap(),
            [CoverageSegment {
                contig: "chr1",
                start: 0,
                end: 2,
                depth: u64::MAX,
            }]
        );
    }

    #[test]
    fn union_merges_nested_and_touching_intervals_with_unsigned_limits() {
        let features = [
            ("chr2", 0, 20),
            ("chr1", 8, 10),
            ("chr1", 1, 8),
            ("chr1", 5, 7),
            ("chr1", 12, 18),
            ("chr3", u64::MAX - 3, u64::MAX - 2),
            ("chr3", u64::MAX - 1, u64::MAX),
        ]
        .map(|(contig, start, end)| Feature {
            id: "input".into(),
            contig: contig.into(),
            start,
            end,
        });
        let touching = unify_peaks(&features, 0).unwrap();
        assert_eq!(&touching[0].id, "chr1:1-10");
        assert_eq!(&touching[1].id, "chr1:12-18");
        let gapped = unify_peaks(&features, 2).unwrap();
        assert_eq!(&gapped[0].id, "chr1:1-18");
        assert_eq!(&gapped[1].id, "chr2:0-20");
        assert_eq!((gapped[2].start, gapped[2].end), (u64::MAX - 3, u64::MAX));
    }
}
