//! Gene-body and promoter accessibility regions from explicit gene definitions.

use crate::{
    Error, Result,
    matrix::{Feature, data_lines, valid_label},
};
use std::{
    collections::{HashMap, HashSet},
    io::BufRead,
};

mod scoring;

pub use scoring::{Scoring, write_scores, write_scores_with_reader};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ActivityRegion {
    GeneBody,
    Promoter,
    GeneBodyAndPromoter,
}

#[derive(Debug)]
struct Gene {
    region: Feature,
    body_start: u64,
    body_end: u64,
    tss: u64,
    strand: &'static str,
}

/// Read one BED6 row per gene. The BED name is the stable gene identifier.
/// The promoter consists of the requested upstream bases, excluding the gene body.
/// Regions are clipped against explicit contig lengths.
pub fn regions(
    reader: impl BufRead,
    sizes: &[(String, u64)],
    mode: ActivityRegion,
    upstream: u64,
) -> Result<Vec<Feature>> {
    Ok(read_definitions(reader, sizes, mode, upstream)?
        .into_iter()
        .map(|gene| gene.region)
        .collect())
}

fn read_definitions(
    reader: impl BufRead,
    sizes: &[(String, u64)],
    mode: ActivityRegion,
    upstream: u64,
) -> Result<Vec<Gene>> {
    if mode == ActivityRegion::Promoter && upstream == 0 {
        return Err(Error::Invalid(
            "promoter-only activity requires nonzero upstream width".into(),
        ));
    }
    let lengths: HashMap<_, _> = sizes
        .iter()
        .map(|(name, size)| (name.as_str(), *size))
        .collect();
    if lengths.len() != sizes.len() {
        return Err(Error::Invalid(
            "genome sizes contain duplicate contigs".into(),
        ));
    }
    let mut ids = HashSet::new();
    let mut features = Vec::new();
    for line in data_lines(reader) {
        let (line_number, line) = line?;
        let mut fields = line.split('\t');
        let (Some(contig), Some(start), Some(end), Some(id), Some(_), Some(strand)) = (
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
        ) else {
            return Err(Error::Invalid(format!(
                "gene BED line {line_number}: expected BED6"
            )));
        };
        let invalid =
            |message: &str| Error::Invalid(format!("gene BED line {line_number}: {message}"));
        let start = start.parse::<u64>().map_err(|_| invalid("invalid start"))?;
        let end = end.parse::<u64>().map_err(|_| invalid("invalid end"))?;
        let limit = *lengths
            .get(contig)
            .ok_or_else(|| invalid("contig missing from genome sizes"))?;
        if !valid_label(id) || id == "." || !ids.insert(id.to_owned()) {
            return Err(invalid("gene identifier is missing or duplicated"));
        }
        if start >= end || end > limit {
            return Err(invalid("gene interval is empty or outside contig bounds"));
        }
        let (strand, tss, promoter) = match strand {
            "+" => ("+", start, (start.saturating_sub(upstream), start)),
            "-" => ("-", end - 1, (end, end.saturating_add(upstream).min(limit))),
            _ => return Err(invalid("expected '+' or '-' strand")),
        };
        let (body_start, body_end) = (start, end);
        let (start, end) = match mode {
            ActivityRegion::GeneBody => (start, end),
            ActivityRegion::Promoter => promoter,
            ActivityRegion::GeneBodyAndPromoter => (start.min(promoter.0), end.max(promoter.1)),
        };
        if start == end {
            return Err(invalid(
                "promoter is empty after clipping at the contig boundary",
            ));
        }
        features.push(Gene {
            region: Feature {
                id: id.to_owned(),
                contig: contig.to_owned(),
                start,
                end,
            },
            body_start,
            body_end,
            tss,
            strand,
        });
    }
    Ok(features)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clips_promoters_on_opposite_strands_and_preserves_identity() {
        let genes: &[u8] = b"chr1\t2\t5\tgene-a\t0\t+\nchr1\t10\t17\tgene-b\t0\t-\n";
        let sizes = [("chr1".to_owned(), 20)];
        let positions = |features: Vec<Feature>| {
            features
                .into_iter()
                .map(|feature| (feature.id, feature.start, feature.end))
                .collect::<Vec<_>>()
        };
        assert_eq!(
            positions(regions(genes, &sizes, ActivityRegion::Promoter, 5).unwrap()),
            [("gene-a".to_owned(), 0, 2), ("gene-b".to_owned(), 17, 20)]
        );
        assert_eq!(
            positions(regions(genes, &sizes, ActivityRegion::GeneBodyAndPromoter, 5).unwrap()),
            [("gene-a".to_owned(), 0, 5), ("gene-b".to_owned(), 10, 20)]
        );
    }
}
