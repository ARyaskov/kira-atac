//! Strict Cell Ranger ATAC and ARC MEX profiles.
use crate::{
    Error, Result,
    fragment::buffered_input,
    matrix::{self, AccessibilityMatrix, CountingStrategy, Feature, numeric_error},
    provenance::Provenance,
};
use flate2::{Compression, write::GzEncoder};
use kira_scio::{CanonicalData, QcOptions, ReadLimits, Reader};
use std::{
    collections::HashSet,
    fs::{self, File},
    io::{BufRead, BufWriter, Write},
    path::{Path, PathBuf},
};
#[derive(Clone, Copy, clap::ValueEnum)]
pub enum Profile {
    #[value(name = "10x-atac")]
    Atac,
    #[value(name = "10x-arc")]
    Arc,
}
#[derive(clap::Args)]
pub struct Import {
    #[arg(long)]
    pub input: PathBuf,
    #[arg(long)]
    pub out: PathBuf,
    #[arg(long, value_enum)]
    pub format: Profile,
    #[arg(long)]
    pub sample: String,
    #[arg(long)]
    pub library: String,
    #[arg(long)]
    pub reference: String,
    #[arg(long, default_value_t = 100_000_000)]
    pub max_entries: usize,
    #[arg(long, default_value_t = 10_000_000)]
    pub max_axis_len: usize,
}
fn invalid(s: &str) -> Error {
    Error::Invalid(s.into())
}
fn text(path: &Path) -> Result<Box<dyn BufRead>> {
    buffered_input(File::open(path)?)
}
fn reader(path: &Path, limits: ReadLimits) -> Result<Reader> {
    if text(path)?.lines().next().transpose()?.as_deref()
        != Some("%%MatrixMarket matrix coordinate integer general")
    {
        return Err(invalid("expected integer coordinate 10x counts"));
    }
    Ok(Reader::new(path)
        .with_limits(limits)
        .with_ensembl_stripping(false)
        .require_feature_types(true)
        .with_qc(QcOptions::sums_only()))
}
fn peak_id(f: &Feature) -> String {
    format!("{}:{}-{}", f.contig, f.start, f.end)
}
fn peak_matrix(data: CanonicalData<u64>, features: Vec<Feature>) -> Result<AccessibilityMatrix> {
    let m = data.metadata;
    if !m.report.is_clean()
        || m.gene_ids.len() != features.len()
        || m.gene_ids.iter().zip(&features).any(|(id, f)| id != &f.id)
        || !m
            .feature_types
            .is_some_and(|v| v.iter().all(|t| t == "Peaks"))
    {
        return Err(invalid("ambiguous peak axis or repaired 10x counts"));
    }
    let (o, r, x) = data.matrix.into_parts();
    AccessibilityMatrix::from_compact(features, m.barcodes, o, r, x)
}
fn atac(dir: &Path, limits: ReadLimits) -> Result<AccessibilityMatrix> {
    // Supply a temporary modality table to the shared typed MTX parser.
    let tmp = tempfile::tempdir()?;
    let mut labels = BufWriter::new(File::create(tmp.path().join("features.tsv"))?);
    let mut features = Vec::new();
    for line in text(&dir.join("peaks.bed"))?.lines() {
        let line = line?;
        if line.split('\t').count() != 3 || features.len() >= limits.max_axis_len {
            return Err(invalid("expected bounded BED3 peaks"));
        }
        let f = matrix::read_bed(line.as_bytes())?
            .pop()
            .ok_or_else(|| invalid("invalid peak interval"))?;
        writeln!(labels, "{0}\t{0}\tPeaks", f.id)?;
        features.push(f);
    }
    labels.flush()?;
    for name in ["matrix.mtx", "barcodes.tsv"] {
        let src = dir.join(name);
        let dst = tmp.path().join(name);
        if !src.is_file() {
            return Err(invalid("missing ATAC matrix or barcodes"));
        }
        if fs::hard_link(&src, &dst).is_err() {
            fs::copy(src, dst)?;
        }
    }
    let data = reader(&tmp.path().join("matrix.mtx"), limits)?
        .read_typed::<u64>()
        .map_err(numeric_error)?;
    peak_matrix(data, features)
}
struct Gex {
    data: CanonicalData<u64>,
    labels: Vec<String>,
}
fn arc(dir: &Path, limits: ReadLimits) -> Result<(AccessibilityMatrix, Option<Gex>)> {
    let mut parts = reader(&dir.join("matrix.mtx.gz"), limits)?
        .read_modalities::<u64>()
        .map_err(numeric_error)?;
    let mut peaks = Vec::new();
    let mut genes = Vec::new();
    for line in text(&dir.join("features.tsv.gz"))?.lines() {
        let line = line?;
        let fields = line.split('\t').collect::<Vec<_>>();
        let &[id, name, kind, contig, start, end] = fields.as_slice() else {
            return Err(invalid("ARC requires six feature fields"));
        };
        if peaks.len() + genes.len() >= limits.max_axis_len {
            return Err(invalid("ARC axis exceeds limit"));
        }
        match kind {
            "Gene Expression" => genes.push(line),
            "Peaks" => {
                let f = Feature {
                    id: id.into(),
                    contig: contig.into(),
                    start: start.parse().map_err(numeric_error)?,
                    end: end.parse().map_err(numeric_error)?,
                };
                if name != id || peak_id(&f) != id {
                    return Err(invalid("ARC peak identifier and interval disagree"));
                }
                peaks.push(f);
            }
            _ => return Err(invalid("unsupported ARC feature type")),
        }
    }
    let peaks = peak_matrix(
        parts
            .remove("Peaks")
            .ok_or_else(|| invalid("missing Peaks modality"))?,
        peaks,
    )?;
    let rna = if let Some(data) = parts.remove("Gene Expression") {
        let rna = Gex {
            data,
            labels: genes,
        };
        rna.check(&peaks)?;
        Some(rna)
    } else {
        None
    };
    if !parts.is_empty() {
        return Err(invalid("unexpected ARC modality"));
    }
    Ok((peaks, rna))
}
impl Gex {
    fn check(&self, peaks: &AccessibilityMatrix) -> Result<()> {
        let m = &self.data.metadata;
        if !m.report.is_clean()
            || m.barcodes != peaks.barcodes()
            || m.gene_ids.len() != self.labels.len()
            || !m
                .feature_types
                .as_ref()
                .is_some_and(|v| v.iter().all(|t| t == "Gene Expression"))
            || self.labels.iter().zip(&m.gene_ids).any(|(label, id)| {
                let fields = label.split('\t').collect::<Vec<_>>();
                fields.len() != 6 || fields[0] != id || fields[2] != "Gene Expression"
            })
        {
            return Err(invalid(
                "GEX features or barcode order disagree with the paired assay",
            ));
        }
        Ok(())
    }
}
fn gzip(path: &Path, write: impl FnOnce(&mut dyn Write) -> Result<()>) -> Result<()> {
    let mut w = GzEncoder::new(BufWriter::new(File::create(path)?), Compression::default());
    write(&mut w)?;
    w.finish()?.flush()?;
    Ok(())
}
fn rows(
    dir: &Path,
    barcodes: &[String],
    rna: Option<&Gex>,
    peaks: Option<&AccessibilityMatrix>,
) -> Result<()> {
    let n = rna.map_or(0, |r| r.labels.len());
    gzip(&dir.join("barcodes.tsv.gz"), |w| {
        for id in barcodes {
            writeln!(w, "{id}")?;
        }
        Ok(())
    })?;
    gzip(&dir.join("features.tsv.gz"), |w| {
        if let Some(r) = rna {
            for label in &r.labels {
                writeln!(w, "{label}")?;
            }
        }
        if let Some(p) = peaks {
            for f in p.features() {
                writeln!(
                    w,
                    "{0}\t{0}\tPeaks\t{1}\t{2}\t{3}",
                    peak_id(f),
                    f.contig,
                    f.start,
                    f.end
                )?;
            }
        }
        Ok(())
    })?;
    gzip(&dir.join("matrix.mtx.gz"), |w| {
        let nr = n + peaks.map_or(0, |m| m.features().len());
        let nz =
            rna.map_or(0, |m| m.data.matrix.values().len()) + peaks.map_or(0, |m| m.values().len());
        writeln!(
            w,
            "%%MatrixMarket matrix coordinate integer general\n{nr} {} {nz}",
            barcodes.len()
        )?;
        for j in 0..barcodes.len() {
            if let Some(r) = rna {
                let a = &r.data.matrix;
                for k in a.col_ptr()[j] as usize..a.col_ptr()[j + 1] as usize {
                    writeln!(
                        w,
                        "{} {} {}",
                        a.row_idx()[k] as u64 + 1,
                        j + 1,
                        a.values()[k]
                    )?;
                }
            }
            if let Some(p) = peaks {
                let (indices, counts) = p.view().segment(j).unwrap();
                for (&i, &v) in indices.iter().zip(counts) {
                    writeln!(w, "{} {} {v}", i as usize + n + 1, j + 1)?;
                }
            }
        }
        Ok(())
    })
}
pub fn import(options: Import) -> Result<()> {
    let limits = ReadLimits {
        max_entries: options.max_entries,
        max_axis_len: options.max_axis_len,
        ..Default::default()
    };
    let (mut matrix, rna) = match options.format {
        Profile::Atac => (atac(&options.input, limits)?, None),
        Profile::Arc => arc(&options.input, limits)?,
    };
    matrix.provenance = Some(Provenance::tenx(
        options.sample,
        options.library,
        options.reference,
    )?);
    let parent = options
        .out
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    if options.out.symlink_metadata().is_ok() {
        return Err(invalid("output already exists"));
    }
    let stage = tempfile::tempdir_in(parent)?;
    let dest = stage.path().join("counts");
    matrix.write_mex(&dest)?;
    if let Some(rna) = rna {
        fs::create_dir(dest.join("gex"))?;
        rows(&dest.join("gex"), matrix.barcodes(), Some(&rna), None)?;
    }
    fs::rename(dest, options.out)?;
    Ok(())
}
pub fn export(
    matrix: &AccessibilityMatrix,
    profile: Profile,
    dir: &Path,
    rna_dir: Option<&Path>,
) -> Result<()> {
    if !matrix.provenance().is_some_and(|p| {
        p.counting == CountingStrategy::Insertion
            && p.coordinate_state == "tn5-adjusted"
            && !p.weight_by_support
            && !p.pseudobulk
    }) {
        return Err(invalid("10x export requires unweighted insertion counts"));
    }
    let mut seen = HashSet::new();
    if matrix
        .features()
        .iter()
        .any(|f| !seen.insert((&f.contig, f.start, f.end)))
    {
        return Err(invalid("10x requires unique genomic intervals"));
    }
    match profile {
        Profile::Atac => {
            let mut peaks = BufWriter::new(File::create(dir.join("peaks.bed"))?);
            for f in matrix.features() {
                writeln!(peaks, "{}\t{}\t{}", f.contig, f.start, f.end)?;
            }
            peaks.flush()?;
            let mut barcodes = BufWriter::new(File::create(dir.join("barcodes.tsv"))?);
            for id in matrix.barcodes() {
                writeln!(barcodes, "{id}")?;
            }
            barcodes.flush()?;
            matrix.write_matrix_market(BufWriter::new(File::create(dir.join("matrix.mtx"))?))
        }
        Profile::Arc => {
            let gex = if let Some(path) = rna_dir {
                let data = reader(&path.join("matrix.mtx.gz"), Default::default())?
                    .read_typed::<u64>()
                    .map_err(numeric_error)?;
                let labels = text(&path.join("features.tsv.gz"))?
                    .lines()
                    .collect::<std::io::Result<Vec<_>>>()?;
                let gex = Gex { data, labels };
                gex.check(matrix)?;
                Some(gex)
            } else {
                None
            };
            rows(dir, matrix.barcodes(), gex.as_ref(), Some(matrix))
        }
    }
}
