//! Cut-site scores from explicit gene regions and optional cis-regulatory links.

use std::{
    collections::{BTreeMap, HashMap},
    fs::File,
    io::{self, BufRead, BufWriter, Seek, Write},
    ops::ControlFlow,
    path::{Path, PathBuf},
};

use clap::{Args, ValueEnum};

use super::{ActivityRegion, Gene, read_definitions};
use crate::{
    Error, Result,
    cache::Cache,
    fragment::{CoordinateState, buffered_input},
    matrix::{Feature, FeatureIndex, data_lines},
    reference,
};

#[derive(Clone, Copy, Debug, Default, serde::Serialize, ValueEnum)]
#[serde(rename_all = "kebab-case")]
enum AmbiguousCuts {
    /// Discard insertions assigned to multiple genes.
    #[default]
    Discard,
    /// Divide each gene's contribution by the number of assigned genes.
    Split,
    /// Allow an insertion to contribute its full weight to several genes.
    All,
}

#[derive(Args, Debug, Default)]
pub struct Scoring {
    /// Distance at which the insertion weight falls to exp(-1).
    #[arg(long)]
    decay_bases: Option<f64>,
    /// Alternative TSSs, in BED6, with the same gene IDs as the gene BED.
    #[arg(long)]
    alternative_tss: Option<PathBuf>,
    /// Cis-regulatory links as TSV with contig, start, end, gene_id, weight.
    #[arg(long)]
    peak_gene_links: Option<PathBuf>,
    /// Assignment policy for insertions overlapping several gene regions.
    #[arg(long, value_enum)]
    ambiguous_cuts: Option<AmbiguousCuts>,
}

impl Scoring {
    pub fn enabled(&self) -> bool {
        self.decay_bases.is_some()
            || self.alternative_tss.is_some()
            || self.peak_gene_links.is_some()
            || self.ambiguous_cuts.is_some()
    }

    pub fn write_metadata(
        &self,
        mut writer: impl Write,
        region: ActivityRegion,
        upstream: u64,
    ) -> Result<()> {
        let region = match region {
            ActivityRegion::GeneBody => "gene-body",
            ActivityRegion::Promoter => "promoter",
            ActivityRegion::GeneBodyAndPromoter => "gene-body-plus-promoter",
        };
        let value = serde_json::json!({
            "units": "weighted_tn5_insertions",
            "weights": "maximum_link_weight_times_nearest_tss_decay",
            "region": region,
            "upstream_bases": upstream,
            "decay_bases": self.decay_bases,
            "alternative_tss": self.alternative_tss.is_some(),
            "peak_gene_links": self.peak_gene_links.is_some(),
            "ambiguous_cuts": self.ambiguous_cuts.unwrap_or_default(),
        });
        serde_json::to_writer_pretty(&mut writer, &value).map_err(crate::matrix::numeric_error)?;
        writeln!(writer)?;
        writer.flush()?;
        Ok(())
    }
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn annotation(path: &Path) -> Result<Box<dyn BufRead>> {
    buffered_input(File::open(path)?)
}

struct Target {
    gene: usize,
    strength: f64,
}

struct TargetSet {
    regions: Vec<Feature>,
    metadata: Vec<Target>,
}

impl TargetSet {
    fn add(&mut self, region: Feature, gene: usize, strength: f64) {
        self.regions.push(region);
        self.metadata.push(Target { gene, strength });
    }

    fn new(
        genes: &[Gene],
        anchors: &[Vec<u64>],
        mode: ActivityRegion,
        upstream: u64,
        sizes: &[(String, u64)],
    ) -> Self {
        let lengths: HashMap<_, _> = sizes.iter().map(|(id, end)| (id.as_str(), *end)).collect();
        let mut targets = Self {
            regions: Vec::new(),
            metadata: Vec::new(),
        };
        for (row, gene) in genes.iter().enumerate() {
            targets.add(gene.region.clone(), row, 1.0);
            if mode == ActivityRegion::GeneBody || upstream == 0 {
                continue;
            }
            for &site in &anchors[row] {
                if site == gene.tss {
                    continue;
                }
                let (start, end) = if gene.strand == "+" {
                    (site.saturating_sub(upstream), site)
                } else {
                    (
                        site + 1,
                        (site + 1)
                            .saturating_add(upstream)
                            .min(lengths[gene.region.contig.as_str()]),
                    )
                };
                if start < end {
                    targets.add(
                        Feature {
                            start,
                            end,
                            ..gene.region.clone()
                        },
                        row,
                        1.0,
                    );
                }
            }
        }
        targets
    }

    fn add_links(
        &mut self,
        reader: impl BufRead,
        genes: &[Gene],
        by_id: &HashMap<&str, usize>,
        sizes: &[(String, u64)],
    ) -> Result<()> {
        let lengths: HashMap<_, _> = sizes.iter().map(|(id, end)| (id.as_str(), *end)).collect();
        for (index, line) in data_lines(reader).enumerate() {
            let (number, line) = line?;
            if index == 0 && line == "contig\tstart\tend\tgene_id\tweight" {
                continue;
            }
            let fields: Vec<_> = line.split('\t').collect();
            let error = || invalid(format!("invalid cis-regulatory link on line {number}"));
            let &[contig, start, end, id, strength] = fields.as_slice() else {
                return Err(error());
            };
            let &gene = by_id.get(id).ok_or_else(error)?;
            let start = start.parse::<u64>().map_err(|_| error())?;
            let end = end.parse::<u64>().map_err(|_| error())?;
            let strength = strength.parse::<f64>().map_err(|_| error())?;
            if contig != genes[gene].region.contig
                || start >= end
                || end > lengths[contig]
                || !strength.is_finite()
                || strength <= 0.0
                || strength > 1.0
            {
                return Err(error());
            }
            self.add(
                Feature {
                    id: id.into(),
                    contig: contig.into(),
                    start,
                    end,
                },
                gene,
                strength,
            );
        }
        Ok(())
    }
}

fn transcription_starts(
    genes: &[Gene],
    by_id: &HashMap<&str, usize>,
    reader: Option<impl BufRead>,
) -> Result<Vec<Vec<u64>>> {
    let mut anchors: Vec<_> = genes.iter().map(|gene| vec![gene.tss]).collect();
    if let Some(reader) = reader {
        for line in data_lines(reader) {
            let (number, line) = line?;
            let fields: Vec<_> = line.split('\t').collect();
            let format = || invalid(format!("invalid alternative TSS on line {number}"));
            let &[contig, start, end, id, _, strand] = fields.as_slice() else {
                return Err(format());
            };
            let &index = by_id.get(id).ok_or_else(format)?;
            let gene = &genes[index];
            let start = start.parse::<u64>().map_err(|_| format())?;
            let end = end.parse::<u64>().map_err(|_| format())?;
            if gene.region.contig != contig
                || gene.strand != strand
                || start < gene.body_start
                || end > gene.body_end
                || start.checked_add(1) != Some(end)
            {
                return Err(format());
            }
            anchors[index].push(start);
        }
    }
    for sites in &mut anchors {
        sites.sort_unstable();
        sites.dedup();
    }
    Ok(anchors)
}

fn nearest_distance(sites: &[u64], cut: u64) -> u64 {
    let after = sites.partition_point(|&site| site < cut);
    after
        .checked_sub(1)
        .map(|i| cut - sites[i])
        .into_iter()
        .chain(sites.get(after).map(|site| site - cut))
        .min()
        .expect("gene has a TSS")
}

/// Write a real-valued gene-by-barcode Matrix Market matrix of insertion scores.
/// Return the primary regions in matrix row order.
pub fn write_scores(
    cache: &Cache,
    genes: impl BufRead,
    sizes: &[(String, u64)],
    region: ActivityRegion,
    upstream: u64,
    scoring: &Scoring,
    writer: impl Write,
) -> Result<Vec<Feature>> {
    write_scores_with_reader(
        cache, genes, sizes, region, upstream, scoring, writer, annotation,
    )
}

/// Like write_scores, with a shared annotation reader for alternate starts and links.
#[allow(clippy::too_many_arguments)]
pub fn write_scores_with_reader(
    cache: &Cache,
    genes: impl BufRead,
    sizes: &[(String, u64)],
    region: ActivityRegion,
    upstream: u64,
    scoring: &Scoring,
    mut writer: impl Write,
    auxiliary_reader: impl Fn(&Path) -> Result<Box<dyn BufRead>>,
) -> Result<Vec<Feature>> {
    if cache.metadata().coordinate_state != CoordinateState::Tn5Adjusted {
        return Err(invalid(
            "gene activity scoring requires Tn5-adjusted insertions",
        ));
    }
    if scoring
        .decay_bases
        .is_some_and(|scale| !scale.is_finite() || scale <= 0.0)
    {
        return Err(invalid("distance decay requires a positive finite scale"));
    }
    reference::check_sizes(cache, sizes)?;
    let genes = read_definitions(genes, sizes, region, upstream)?;
    if genes.is_empty() {
        return Err(invalid("gene activity requires at least one gene"));
    }
    let by_id: HashMap<_, _> = genes
        .iter()
        .enumerate()
        .map(|(row, gene)| (gene.region.id.as_str(), row))
        .collect();
    let alternatives = scoring
        .alternative_tss
        .as_deref()
        .map(&auxiliary_reader)
        .transpose()?;
    let tss = transcription_starts(&genes, &by_id, alternatives)?;
    let mut targets = TargetSet::new(&genes, &tss, region, upstream, sizes);
    if let Some(path) = &scoring.peak_gene_links {
        targets.add_links(auxiliary_reader(path)?, &genes, &by_id, sizes)?;
    }
    reference::check_overlap(
        cache,
        targets.regions.iter().map(|target| target.contig.as_str()),
        "gene scoring regions",
    )?;
    let index = FeatureIndex::new(&targets.regions)?;
    let mut scratch = BufWriter::new(tempfile::tempfile()?);
    let mut entries = 0usize;
    let names = cache.barcode_names();
    let mut hits = BTreeMap::<usize, f64>::new();
    let mut line = Vec::new();
    let mut scores = BTreeMap::<usize, f64>::new();
    for cell in 0..names.len() {
        crate::resources::checkpoint(cell)?;
        scores.clear();
        for fragment in cache.by_cell_id(cell) {
            for cut in [fragment.start, fragment.end - 1] {
                hits.clear();
                let _ = index.visit::<()>(fragment.contig, cut, cut + 1, |row, _, _| {
                    let target = &targets.metadata[row];
                    let weight = hits.entry(target.gene).or_default();
                    *weight = weight.max(target.strength);
                    ControlFlow::Continue(())
                });
                let policy = scoring.ambiguous_cuts.unwrap_or_default();
                if hits.len() > 1 && matches!(policy, AmbiguousCuts::Discard) {
                    continue;
                }
                let denominator = if matches!(policy, AmbiguousCuts::Split) {
                    hits.len() as f64
                } else {
                    1.0
                };
                for (&gene, &weight) in &hits {
                    let decay = scoring.decay_bases.map_or(1.0, |scale| {
                        (-(nearest_distance(&tss[gene], cut) as f64) / scale).exp()
                    });
                    *scores.entry(gene).or_default() += weight * decay / denominator;
                }
            }
        }
        for (&gene, &value) in &scores {
            if value > 0.0 {
                line.clear();
                writeln!(line, "{} {} {value}", gene + 1, cell + 1)?;
                crate::resources::charge(line.len() as u64)?;
                scratch.write_all(&line)?;
                entries = entries
                    .checked_add(1)
                    .ok_or_else(|| invalid("too many gene activity entries"))?;
            }
        }
    }
    writeln!(writer, "%%MatrixMarket matrix coordinate real general")?;
    writeln!(writer, "{} {} {entries}", genes.len(), names.len())?;
    scratch.rewind()?;
    let mut file = scratch.into_inner().map_err(|error| error.into_error())?;
    io::copy(&mut file, &mut writer)?;
    writer.flush()?;
    Ok(genes.into_iter().map(|gene| gene.region).collect())
}
