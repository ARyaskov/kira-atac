//! Strict Cell Ranger ATAC and ARC MEX profiles.
use crate::{
    Error, Result,
    fragment::buffered_input,
    matrix::{self, AccessibilityMatrix, CountingStrategy, Feature, numeric_error},
    normalization::file_digest,
    provenance::{Deduplication, Provenance},
};
use flate2::{Compression, write::GzEncoder};
use kira_scio::{CanonicalData, QcOptions, ReadLimits, Reader};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{
    collections::HashSet,
    fs::{self, File},
    io::{BufRead, BufWriter, Write},
    path::{Path, PathBuf},
};
#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Profile {
    #[value(name = "10x-atac")]
    #[serde(rename = "10x-atac")]
    Atac,
    #[value(name = "10x-arc")]
    #[serde(rename = "10x-arc")]
    Arc,
    Multiome,
}

impl Profile {
    fn files(self) -> [&'static str; 3] {
        match self {
            Self::Atac => ["matrix.mtx", "barcodes.tsv", "peaks.bed"],
            Self::Arc | Self::Multiome => GEX_FILES,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, clap::ValueEnum, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum BarcodeState {
    #[default]
    Unknown,
    Raw,
    Filtered,
}

impl BarcodeState {
    fn as_str(self) -> &'static str {
        match self {
            Self::Unknown => "unknown",
            Self::Raw => "raw",
            Self::Filtered => "filtered",
        }
    }
}

const GEX_FILES: [&str; 3] = ["matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz"];
const INTERCHANGE_MANIFEST: &str = "kira_tenx.json";

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ProfileManifest {
    version: u32,
    profile: Profile,
    reference: String,
    barcode_state: BarcodeState,
    paired: bool,
    content_sha256: String,
}

fn bundle_digest(dir: &Path, files: [&str; 3]) -> Result<String> {
    let mut digest = Sha256::new();
    for name in files {
        digest.update(name.as_bytes());
        digest.update([0]);
        digest.update(file_digest(&dir.join(name))?.as_bytes());
    }
    Ok(crate::reference::finish(digest))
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
    /// Whether this matrix includes background barcodes or only called cells.
    #[arg(long, value_enum)]
    pub barcode_state: Option<BarcodeState>,
    /// Preprocessing declaration for a reconstructed Multiome matrix.
    #[arg(long, value_enum, required_if_eq("format", "multiome"))]
    pub deduplication: Option<Deduplication>,
    #[arg(skip)]
    pub max_entries: usize,
    #[arg(skip)]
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
        crate::resources::charge(2 * f.id.len() as u64 + 8)?;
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
            crate::resources::charge(fs::metadata(&src)?.len())?;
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
fn arc(
    dir: &Path,
    limits: ReadLimits,
    profile: Profile,
) -> Result<(AccessibilityMatrix, Option<Gex>)> {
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
            "Gene Expression" => {
                gene_locus(name, contig, start, end, profile)?;
                genes.push(line);
            }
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
        rna.check(&peaks, profile)?;
        Some(rna)
    } else {
        None
    };
    if !parts.is_empty() {
        return Err(invalid("unexpected ARC modality"));
    }
    Ok((peaks, rna))
}
fn gene_locus(name: &str, contig: &str, start: &str, end: &str, profile: Profile) -> Result<()> {
    if !matrix::valid_label(name) {
        return Err(invalid("invalid GEX feature name"));
    }
    // Cell Ranger ARC writes an empty contig and two -1 coordinates when
    // the annotation does not supply a callable gene TSS.
    if [contig, start, end] == ["", "-1", "-1"]
        || profile == Profile::Multiome && [contig, start, end] == ["NA"; 3]
    {
        return Ok(());
    }
    if !matrix::valid_label(contig) || matches!(contig, "." | "NA") {
        return Err(invalid("invalid GEX TSS contig"));
    }
    let start = start
        .parse::<u64>()
        .map_err(|_| invalid("invalid GEX TSS start"))?;
    let end = end
        .parse::<u64>()
        .map_err(|_| invalid("invalid GEX TSS end"))?;
    if start >= end {
        return Err(invalid(
            "GEX TSS coordinates must be a nonempty half-open interval",
        ));
    }
    Ok(())
}

impl Gex {
    fn check(&self, peaks: &AccessibilityMatrix, profile: Profile) -> Result<()> {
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
                let &[key, name, "Gene Expression", contig, start, end] = fields.as_slice() else {
                    return true;
                };
                key != id || gene_locus(name, contig, start, end, profile).is_err()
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
        Profile::Arc | Profile::Multiome => arc(&options.input, limits, options.format)?,
    };
    let recorded: Option<ProfileManifest> =
        match File::open(options.input.join(INTERCHANGE_MANIFEST)) {
            Ok(file) => Some(serde_json::from_reader(file).map_err(numeric_error)?),
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => None,
            Err(error) => return Err(error.into()),
        };
    if let Some(ref manifest) = recorded
        && (manifest.version != 1
            || manifest.profile != options.format
            || manifest.reference != options.reference
            || manifest.paired != rna.is_some()
            || manifest.content_sha256 != bundle_digest(&options.input, options.format.files())?
            || options
                .barcode_state
                .is_some_and(|state| state != manifest.barcode_state))
    {
        return Err(invalid(
            "matrix and declarations disagree with the 10x profile manifest",
        ));
    }
    let deduplication = match (options.format, options.deduplication) {
        (Profile::Multiome, Some(state))
            if recorded.is_none() || state == Deduplication::Collapsed =>
        {
            state
        }
        (Profile::Multiome, _) => {
            return Err(invalid(
                "declare the deduplication state of the Multiome input",
            ));
        }
        (_, None | Some(Deduplication::Collapsed)) => Deduplication::Collapsed,
        _ => {
            return Err(invalid(
                "use the Multiome profile for counts without verified collapsed provenance",
            ));
        }
    };
    let state = recorded
        .as_ref()
        .map(|r| r.barcode_state)
        .or(options.barcode_state)
        .unwrap_or_default();
    let mut provenance = Provenance::tenx(options.sample, options.library, options.reference)?;
    provenance.deduplication = deduplication;
    provenance.barcode_state = state.as_str().into();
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
    if let Some(rna) = &rna {
        let gex = stage.path().join("gex");
        fs::create_dir(&gex)?;
        rows(&gex, matrix.barcodes(), Some(rna), None)?;
        provenance.paired_gex_sha256 = Some(bundle_digest(&gex, GEX_FILES)?);
    }
    matrix.provenance = Some(provenance);
    matrix.write_mex(&dest)?;
    if rna.is_some() {
        fs::rename(stage.path().join("gex"), dest.join("gex"))?;
    }
    crate::resources::check_rss()?;
    fs::rename(dest, options.out)?;
    Ok(())
}
pub fn export(
    matrix: &AccessibilityMatrix,
    profile: Profile,
    dir: &Path,
    rna_dir: Option<&Path>,
) -> Result<()> {
    export_limited(matrix, profile, dir, rna_dir, ReadLimits::default())
}

pub fn export_limited(
    matrix: &AccessibilityMatrix,
    profile: Profile,
    dir: &Path,
    rna_dir: Option<&Path>,
    limits: ReadLimits,
) -> Result<()> {
    if matrix.features().len().max(matrix.barcodes().len()) > limits.max_axis_len
        || matrix.values().len() > limits.max_entries
    {
        return Err(invalid("matrix exceeds the configured 10x export limits"));
    }
    let provenance = matrix
        .provenance()
        .filter(|p| {
            p.counting == CountingStrategy::Insertion
                && p.coordinate_state == "tn5-adjusted"
                && p.deduplication == Deduplication::Collapsed
                && !p.weight_by_support
                && !p.pseudobulk
        })
        .ok_or_else(|| {
            invalid("10x export requires unweighted insertion counts from collapsed fragments")
        })?;
    let state = match provenance.barcode_state.as_str() {
        "raw" => BarcodeState::Raw,
        "filtered" => BarcodeState::Filtered,
        _ => BarcodeState::Unknown,
    };
    let mut seen = HashSet::new();
    if matrix
        .features()
        .iter()
        .any(|f| !seen.insert((&f.contig, f.start, f.end)))
    {
        return Err(invalid("10x requires unique genomic intervals"));
    }
    let paired = match profile {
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
            matrix.write_matrix_market(BufWriter::new(File::create(dir.join("matrix.mtx"))?))?;
            false
        }
        Profile::Arc | Profile::Multiome => {
            if let Some(expected) = &provenance.paired_gex_sha256 {
                let path = rna_dir
                    .ok_or_else(|| invalid("missing GEX files declared by the paired assay"))?;
                if &bundle_digest(path, GEX_FILES)? != expected {
                    return Err(invalid("GEX files disagree with the paired assay manifest"));
                }
            }
            let gex = if let Some(path) = rna_dir {
                let data = reader(&path.join("matrix.mtx.gz"), limits)?
                    .read_typed::<u64>()
                    .map_err(numeric_error)?;
                let labels = text(&path.join("features.tsv.gz"))?
                    .lines()
                    .collect::<std::io::Result<Vec<_>>>()?;
                let gex = Gex { data, labels };
                gex.check(matrix, profile)?;
                if gex.labels.len() > limits.max_axis_len - matrix.features().len()
                    || gex.data.matrix.values().len() > limits.max_entries - matrix.values().len()
                {
                    return Err(invalid(
                        "combined ARC matrix exceeds the configured axis or entry limits",
                    ));
                }
                Some(gex)
            } else {
                None
            };
            rows(dir, matrix.barcodes(), gex.as_ref(), Some(matrix))?;
            gex.is_some()
        }
    };
    let manifest = ProfileManifest {
        version: 1,
        profile,
        reference: provenance
            .reference
            .clone()
            .ok_or_else(|| invalid("10x export requires a reference identity"))?,
        barcode_state: state,
        paired,
        content_sha256: bundle_digest(dir, profile.files())?,
    };
    let mut writer = BufWriter::new(File::create(dir.join(INTERCHANGE_MANIFEST))?);
    serde_json::to_writer_pretty(&mut writer, &manifest).map_err(numeric_error)?;
    writeln!(writer)?;
    writer.flush()?;
    Ok(())
}
