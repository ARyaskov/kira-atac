use std::{collections::HashMap, io::BufRead};

use crate::{Result, matrix::data_lines};

use super::invalid;

#[derive(Clone, Copy)]
struct Segment {
    start: u64,
    end: u64,
    weight: [u64; 2],
}

pub struct BackgroundWeights {
    segments: HashMap<String, Vec<Segment>>,
}

impl BackgroundWeights {
    /// Load a complete, positive integer exposure track for the supplied genome.
    ///
    /// Column four gives the relative mass per base. An optional fifth
    /// column supplies a separate mass for the fragment's right endpoint.
    pub fn read(reader: impl BufRead, lengths: &[(String, u64)]) -> Result<Self> {
        let mut segments = HashMap::<String, Vec<Segment>>::new();
        let lengths = crate::matrix::contig_lengths(lengths)?;
        for line in data_lines(reader) {
            let (line_number, text) = line?;
            let fields: Vec<_> = text.split('\t').collect();
            let invalid_record =
                || invalid(&format!("invalid background weights on line {line_number}"));
            if !(4..=5).contains(&fields.len()) {
                return Err(invalid_record());
            }
            let integer = |field: &str| field.parse::<u64>().map_err(|_| invalid_record());
            let contig = fields[0];
            let start = integer(fields[1])?;
            let end = integer(fields[2])?;
            let left = integer(fields[3])?;
            let right = fields.get(4).map_or(Ok(left), |value| integer(value))?;
            if left == 0
                || right == 0
                || start >= end
                || lengths.get(contig).is_none_or(|&length| end > length)
            {
                return Err(invalid_record());
            }
            segments.entry(contig.into()).or_default().push(Segment {
                start,
                end,
                weight: [left, right],
            });
        }
        for (contig, length) in lengths {
            let spans = segments.entry(contig.into()).or_default();
            spans.sort_unstable_by_key(|span| span.start);
            let mut end = 0;
            for segment in spans {
                if segment.start != end {
                    return Err(invalid(&format!(
                        "background weights must tile {contig} without gaps or overlaps"
                    )));
                }
                end = segment.end;
            }
            if end != length {
                return Err(invalid(&format!(
                    "background weights must cover all of {contig}"
                )));
            }
        }
        Ok(Self { segments })
    }

    pub(super) fn check_genome(&self, lengths: &HashMap<&str, u64>) -> Result<()> {
        if self.segments.len() != lengths.len()
            || lengths.iter().any(|(&contig, &length)| {
                self.segments
                    .get(contig)
                    .and_then(|segs| segs.last())
                    .map(|seg| seg.end)
                    != Some(length)
            })
        {
            return Err(invalid(
                "background weights and supplied genome dictionary disagree",
            ));
        }
        Ok(())
    }

    pub(super) fn exposure(&self, contig: &str, masks: &[(u64, u64)]) -> WeightedExposure {
        let mut result = WeightedExposure::default();
        let mut mask = 0;
        for &segment in &self.segments[contig] {
            let mut start = segment.start;
            while let Some(&(left, right)) = masks.get(mask) {
                if right <= start {
                    mask += 1;
                    continue;
                }
                if left >= segment.end {
                    break;
                }
                if start < left {
                    result.push(start, left, segment.weight);
                }
                start = right;
                if start >= segment.end {
                    break;
                }
                mask += 1;
            }
            if start < segment.end {
                result.push(start, segment.end, segment.weight);
            }
        }
        result
    }
}

#[derive(Default)]
pub(super) struct WeightedExposure {
    segments: Vec<Segment>,
    prefix: Vec<[u128; 2]>,
}

impl WeightedExposure {
    fn push(&mut self, start: u64, end: u64, weight: [u64; 2]) {
        let previous = self.prefix.last().copied().unwrap_or_default();
        self.segments.push(Segment { start, end, weight });
        // Nonoverlapping segments with u64 widths and weights fit into u128
        // even if every base has the maximum weight.
        let width = u128::from(end - start);
        self.prefix.push(std::array::from_fn(|j| {
            previous[j] + width * u128::from(weight[j])
        }));
    }

    fn prefix_at(&self, point: u64) -> [u128; 2] {
        let index = self
            .segments
            .partition_point(|segment| segment.end <= point);
        let previous = index.checked_sub(1).map_or([0; 2], |i| self.prefix[i]);
        let Some(segment) = self.segments.get(index) else {
            return previous;
        };
        let partial = u128::from(point.saturating_sub(segment.start));
        std::array::from_fn(|j| previous[j] + partial * u128::from(segment.weight[j]))
    }

    pub(super) fn mass(&self, start: u64, end: u64) -> [u128; 2] {
        let from = self.prefix_at(start);
        let to = self.prefix_at(end);
        std::array::from_fn(|j| to[j] - from[j])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integer_exposure_matches_weighted_basewise_sum_across_mask_boundaries() -> Result<()> {
        let segments = [(0_u64, 8_u64, 3_u64, 5_u64), (8, 19, 7, 1), (19, 22, 2, 34)];
        let table = segments
            .iter()
            .map(|(start, end, left, right)| format!("c\t{start}\t{end}\t{left}\t{right}\n"))
            .collect::<String>();
        let excluded = [(0, 1), (4, 10), (17, 18), (19, 21)];
        let exposure = BackgroundWeights::read(table.as_bytes(), &[("c".into(), 22)])?
            .exposure("c", &excluded);
        for start in 0..22 {
            for end in start..=22 {
                let mut expected = [0, 0];
                for pos in start..end {
                    if excluded
                        .iter()
                        .any(|&(left, right)| left <= pos && pos < right)
                    {
                        continue;
                    }
                    let (_, _, a, b) = segments
                        .iter()
                        .copied()
                        .find(|&(left, right, _, _)| left <= pos && pos < right)
                        .unwrap();
                    expected[0] += u128::from(a);
                    expected[1] += u128::from(b);
                }
                assert_eq!(exposure.mass(start, end), expected);
            }
        }
        Ok(())
    }
}
