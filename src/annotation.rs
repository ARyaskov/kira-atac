//! Peak proximity and overlap annotations against explicit stranded BED6 genes.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, Write};
use std::ops::ControlFlow;

use crate::fragment::Strand;
use crate::matrix::{Feature, FeatureIndex, contig_lengths, data_lines, valid_label};
use crate::{Error, Result};

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PeakAnnotation {
    pub peak_id: String,
    pub gene_id: Option<String>,
    pub overlaps_gene_body: bool,
    pub overlaps_promoter: bool,
    pub nearest_tss: bool,
    pub tss_position: Option<u64>,
    pub gene_strand: Option<Strand>,
    /// Distance to the closest peak base in the direction of transcription.
    /// Negative values are upstream and an overlapping TSS has distance zero.
    pub signed_tss_distance: Option<i128>,
}

struct Gene {
    body: Feature,
    promoter: Option<(u64, u64)>,
    strand: Strand,
}

impl Gene {
    fn tss(&self) -> u64 {
        match self.strand {
            Strand::Forward => self.body.start,
            Strand::Reverse => self.body.end - 1,
        }
    }
}

fn read_genes(
    reader: impl BufRead,
    lengths: &HashMap<&str, u64>,
    upstream: u64,
) -> Result<Vec<Gene>> {
    let mut genes = Vec::new();
    let mut ids = HashSet::new();
    for result in data_lines(reader) {
        let (line_number, line) = result?;
        let invalid = |reason| Error::Invalid(format!("gene BED line {line_number}: {reason}"));
        let mut fields = line.split('\t');
        let (Some(contig), Some(start), Some(end), Some(id), Some(_), Some(strand)) = (
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
        ) else {
            return Err(invalid("expected BED6"));
        };
        let start = start.parse::<u64>().map_err(|_| invalid("invalid start"))?;
        let end = end.parse::<u64>().map_err(|_| invalid("invalid end"))?;
        let limit = *lengths
            .get(contig)
            .ok_or_else(|| invalid("contig missing from genome sizes"))?;
        if start >= end || end > limit {
            return Err(invalid("gene interval is empty or outside contig bounds"));
        }
        if !valid_label(id) || id == "." || !ids.insert(id.to_owned()) {
            return Err(invalid("gene identifier is missing or duplicated"));
        }
        let (strand, promoter) = match strand {
            "+" => (Strand::Forward, (start.saturating_sub(upstream), start)),
            "-" => (
                Strand::Reverse,
                (end, end.saturating_add(upstream).min(limit)),
            ),
            _ => return Err(invalid("expected '+' or '-' strand")),
        };
        genes.push(Gene {
            body: Feature {
                id: id.to_owned(),
                contig: contig.to_owned(),
                start,
                end,
            },
            promoter: (promoter.0 < promoter.1).then_some(promoter),
            strand,
        });
    }
    genes.sort_unstable_by(|a, b| a.body.id.cmp(&b.body.id));
    Ok(genes)
}

#[derive(Default)]
struct Relationship {
    body: bool,
    promoter: bool,
    nearest: bool,
}

fn mark_nearest(
    tss: &[(u64, usize)],
    start: u64,
    end: u64,
    matches: &mut BTreeMap<usize, Relationship>,
) {
    let first = tss.partition_point(|(position, _)| *position < start);
    let after = tss.partition_point(|(position, _)| *position < end);
    if first < after {
        for &(_, row) in &tss[first..after] {
            matches.entry(row).or_default().nearest = true;
        }
        return;
    }

    let left = first.checked_sub(1).map(|index| tss[index].0);
    let right = tss.get(after).map(|&(position, _)| position);
    let left_distance = left.map(|position| start - position);
    let right_distance = right.map(|position| position - (end - 1));
    let minimum = left_distance.into_iter().chain(right_distance).min();
    for (position, distance) in left
        .zip(left_distance)
        .into_iter()
        .chain(right.zip(right_distance))
    {
        if Some(distance) == minimum {
            let start = tss.partition_point(|&(tss_position, _)| tss_position < position);
            let end = tss.partition_point(|&(tss_position, _)| tss_position <= position);
            for &(_, row) in &tss[start..end] {
                matches.entry(row).or_default().nearest = true;
            }
        }
    }
}

/// Report candidate peak–gene associations. Emit all overlapping bodies or
/// promoters and all genes tied for nearest TSS. Use source peak order then
/// lexicographic gene ID order. Each gene is one stranded BED6 interval; the
/// transcription start is `start` on '+' and `end - 1` on '-'. Promoters are
/// the clipped upstream interval outside the gene; a width of zero omits them.
/// Contig names are literal and each interval must lie within genome sizes.
pub fn annotate(
    peaks: &[Feature],
    genes: impl BufRead,
    sizes: &[(String, u64)],
    upstream: u64,
) -> Result<Vec<PeakAnnotation>> {
    let lengths = contig_lengths(sizes)?;
    let genes = read_genes(genes, &lengths, upstream)?;
    let bodies: Vec<_> = genes.iter().map(|gene| gene.body.clone()).collect();
    let promoters: Vec<_> = genes
        .iter()
        .enumerate()
        .filter_map(|(row, gene)| {
            let (start, end) = gene.promoter?;
            let feature = Feature {
                start,
                end,
                ..gene.body.clone()
            };
            Some((row, feature))
        })
        .collect();
    let (promoter_rows, promoters): (Vec<usize>, Vec<Feature>) = promoters.into_iter().unzip();
    let bodies = FeatureIndex::new(&bodies)?;
    let promoters = FeatureIndex::new(&promoters)?;

    let mut tss_by_contig = HashMap::<&str, Vec<(u64, usize)>>::new();
    for (row, gene) in genes.iter().enumerate() {
        tss_by_contig
            .entry(&gene.body.contig)
            .or_default()
            .push((gene.tss(), row));
    }
    for tss in tss_by_contig.values_mut() {
        tss.sort_unstable();
    }

    let mut annotations = Vec::new();
    let mut ids = HashSet::new();
    for peak in peaks {
        if !valid_label(&peak.id) || !ids.insert(&peak.id) {
            return Err(Error::Invalid(format!(
                "invalid or duplicate peak ID: {}",
                peak.id
            )));
        }
        let limit = lengths.get(peak.contig.as_str()).ok_or_else(|| {
            Error::Invalid(format!(
                "peak contig missing from genome sizes: {}",
                peak.contig
            ))
        })?;
        if peak.start >= peak.end || peak.end > *limit {
            return Err(Error::Invalid(format!(
                "peak interval is empty or outside contig bounds: {}",
                peak.id
            )));
        }

        let mut matches = BTreeMap::<usize, Relationship>::new();
        let _ = bodies.visit::<()>(&peak.contig, peak.start, peak.end, |row, _, _| {
            matches.entry(row).or_default().body = true;
            ControlFlow::Continue(())
        });
        let _ = promoters.visit::<()>(&peak.contig, peak.start, peak.end, |row, _, _| {
            matches.entry(promoter_rows[row]).or_default().promoter = true;
            ControlFlow::Continue(())
        });
        if let Some(tss) = tss_by_contig.get(peak.contig.as_str()) {
            mark_nearest(tss, peak.start, peak.end, &mut matches);
        }
        if matches.is_empty() {
            annotations.push(PeakAnnotation {
                peak_id: peak.id.clone(),
                gene_id: None,
                overlaps_gene_body: false,
                overlaps_promoter: false,
                nearest_tss: false,
                tss_position: None,
                gene_strand: None,
                signed_tss_distance: None,
            });
        }
        for (row, relationship) in matches {
            let gene = &genes[row];
            let tss = gene.tss();
            let closest = tss.clamp(peak.start, peak.end - 1);
            let forward_distance = i128::from(closest) - i128::from(tss);
            let distance = match gene.strand {
                Strand::Forward => forward_distance,
                Strand::Reverse => -forward_distance,
            };
            annotations.push(PeakAnnotation {
                peak_id: peak.id.clone(),
                gene_id: Some(gene.body.id.clone()),
                overlaps_gene_body: relationship.body,
                overlaps_promoter: relationship.promoter,
                nearest_tss: relationship.nearest,
                tss_position: Some(tss),
                gene_strand: Some(gene.strand),
                signed_tss_distance: Some(distance),
            });
        }
    }
    Ok(annotations)
}

pub fn write_tsv(annotations: &[PeakAnnotation], mut writer: impl Write) -> Result<()> {
    writeln!(
        writer,
        "peak_id\tgene_id\tgene_body_overlap\tpromoter_overlap\tnearest_tss\ttss_position\tgene_strand\tsigned_tss_distance",
    )?;
    for row in annotations {
        let strand = match row.gene_strand {
            Some(Strand::Forward) => "+",
            Some(Strand::Reverse) => "-",
            None => "NA",
        };
        let tss = row
            .tss_position
            .map_or_else(|| "NA".to_owned(), |value| value.to_string());
        let distance = row
            .signed_tss_distance
            .map_or_else(|| "NA".to_owned(), |value| value.to_string());
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{tss}\t{strand}\t{distance}",
            row.peak_id,
            row.gene_id.as_deref().unwrap_or("NA"),
            row.overlaps_gene_body,
            row.overlaps_promoter,
            row.nearest_tss,
        )?;
    }
    writer.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::read_bed;

    #[test]
    fn annotation_preserves_ties_and_strand_oriented_distances() -> Result<()> {
        let genes =
            "chr1\t7\t10\tz-minus\t0\t-\nchr1\t3\t7\ta-plus\t0\t+\nchr1\t6\t10\tb-minus\t0\t-\n";
        let peaks = read_bed(
            "chr1\t5\t8\ttie\nchr1\t0\t3\tplus-promoter\nchr1\t10\t12\tminus-promoter\nchr1\t3\t4\tat-tss\nchr2\t1\t2\tno-model\n".as_bytes()
        )?;
        let sizes = [("chr2".into(), 10), ("chr1".into(), 12)];
        let result = annotate(&peaks, genes.as_bytes(), &sizes, 5)?;
        let summary: Vec<_> = result
            .iter()
            .map(|row| {
                (
                    row.peak_id.as_str(),
                    row.gene_id.as_deref(),
                    row.overlaps_gene_body,
                    row.overlaps_promoter,
                    row.nearest_tss,
                    row.tss_position,
                    row.signed_tss_distance,
                )
            })
            .collect();
        assert_eq!(
            summary,
            [
                ("tie", Some("a-plus"), true, false, true, Some(3), Some(2)),
                ("tie", Some("b-minus"), true, false, true, Some(9), Some(2)),
                ("tie", Some("z-minus"), true, false, true, Some(9), Some(2)),
                (
                    "plus-promoter",
                    Some("a-plus"),
                    false,
                    true,
                    true,
                    Some(3),
                    Some(-1)
                ),
                (
                    "minus-promoter",
                    Some("b-minus"),
                    false,
                    true,
                    true,
                    Some(9),
                    Some(-1)
                ),
                (
                    "minus-promoter",
                    Some("z-minus"),
                    false,
                    true,
                    true,
                    Some(9),
                    Some(-1)
                ),
                (
                    "at-tss",
                    Some("a-plus"),
                    true,
                    false,
                    true,
                    Some(3),
                    Some(0)
                ),
                ("no-model", None, false, false, false, None, None),
            ]
        );
        let mut rendered = Vec::new();
        write_tsv(&result, &mut rendered)?;
        let rendered = String::from_utf8(rendered).expect("TSV encoded as UTF-8");
        assert!(rendered.contains("minus-promoter\tb-minus\tfalse\ttrue\ttrue\t9\t-\t-1\n"));
        assert!(rendered.ends_with("no-model\tNA\tfalse\tfalse\tfalse\tNA\tNA\tNA\n"));
        Ok(())
    }

    #[test]
    fn gene_body_overlap_is_reported_even_when_another_tss_is_nearer() -> Result<()> {
        let genes = "chr1\t0\t20\tlarge\t0\t+\nchr1\t14\t16\tsmall\t0\t+\n";
        let peaks = read_bed("chr1\t13\t14\tp\n".as_bytes())?;
        let result = annotate(&peaks, genes.as_bytes(), &[("chr1".into(), 20)], 0)?;
        assert_eq!(result.len(), 2);
        assert_eq!(result[0].gene_id.as_deref(), Some("large"));
        assert!(result[0].overlaps_gene_body);
        assert!(!result[0].nearest_tss);
        assert_eq!(result[0].signed_tss_distance, Some(13));
        assert_eq!(result[1].gene_id.as_deref(), Some("small"));
        assert!(!result[1].overlaps_gene_body);
        assert!(!result[1].overlaps_promoter);
        assert!(result[1].nearest_tss);
        assert_eq!(result[1].signed_tss_distance, Some(-1));
        Ok(())
    }

    #[test]
    fn annotation_checks_literal_contigs_and_full_width_coordinates() -> Result<()> {
        let sizes = [("chr1".into(), u64::MAX)];
        let start = u64::MAX - 1;
        let gene = format!("chr1\t{start}\t{}\tdistant\t0\t+\n", u64::MAX);
        let peaks = read_bed("chr1\t0\t1\tp\n".as_bytes())?;
        let result = annotate(&peaks, gene.as_bytes(), &sizes, 0)?;
        assert_eq!(result[0].signed_tss_distance, Some(-i128::from(start)));
        let different_contig = read_bed("1\t0\t1\tp\n".as_bytes())?;
        assert!(annotate(&different_contig, gene.as_bytes(), &sizes, 0).is_err());
        assert!(annotate(&peaks, gene.as_bytes(), &[("chr1".into(), 20)], 0).is_err());
        assert!(annotate(&peaks, "chr1\t1\t2\tbad\t0\t.\n".as_bytes(), &sizes, 5).is_err());
        Ok(())
    }
}
