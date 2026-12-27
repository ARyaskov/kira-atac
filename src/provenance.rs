//! Versioned metadata for raw counts, normalized values and pseudobulk groups.
use crate::{
    Error, Result,
    cache::Cache,
    matrix::{CountingStrategy, Feature, MatrixOptions, numeric_error},
    reference::{Identity, finish},
};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{
    fs::File,
    io::{BufReader, BufWriter, Write},
    path::Path,
};

/// Declared preprocessing of the input rows, independent of read support.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum Deduplication {
    #[default]
    Unknown,
    Collapsed,
    Uncollapsed,
}

const FILE: &str = "matrix_metadata.json";
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Source {
    sample: String,
    library: String,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Provenance {
    pub counting: CountingStrategy,
    pub weight_by_support: bool,
    pub coordinate_state: String,
    pub deduplication: Deduplication,
    pub reference: Option<String>,
    pub sizes_sha256: Option<String>,
    pub sequence_sha256: Option<String>,
    pub pseudobulk: bool,
    sources: Vec<Source>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Manifest {
    schema_version: u32,
    producer: String,
    matrix_state: String,
    orientation: String,
    coordinates: String,
    features_sha256: String,
    columns_sha256: String,
    tfidf_parameters_sha256: Option<String>,
    provenance: Option<Provenance>,
}

impl Provenance {
    pub(crate) fn new(options: &MatrixOptions) -> Self {
        Self {
            counting: options.counting,
            weight_by_support: options.weight_by_support,
            coordinate_state: options.coordinates.to_string(),
            deduplication: Deduplication::Unknown,
            reference: None,
            sizes_sha256: None,
            sequence_sha256: None,
            pseudobulk: false,
            sources: Vec::new(),
        }
    }

    pub(crate) fn tenx(sample: String, library: String, reference: String) -> Result<Self> {
        if [&sample, &library, &reference]
            .iter()
            .any(|s| !crate::matrix::valid_label(s))
        {
            return Err(Error::Invalid("invalid source labels".into()));
        }
        let mut p = Self::new(&MatrixOptions {
            counting: CountingStrategy::Insertion,
            coordinates: crate::fragment::CoordinateState::Tn5Adjusted,
            weight_by_support: false,
        });
        p.sources = vec![Source { sample, library }];
        p.reference = Some(reference);
        p.deduplication = Deduplication::Collapsed;
        Ok(p)
    }

    pub(crate) fn source(&mut self, cache: &Cache, sizes: Option<&[(String, u64)]>) -> Result<()> {
        let meta = cache.metadata();
        if self.coordinate_state != meta.coordinate_state.to_string() {
            return Err(Error::Invalid("coordinate state mismatch".into()));
        }
        self.sources = vec![Source {
            sample: meta.sample.clone(),
            library: meta.library.clone(),
        }];
        self.reference = Some(meta.reference.clone());
        if let Some(sizes) = sizes {
            crate::reference::check_sizes(cache, sizes)?;
            self.sizes_sha256 = Some(Identity::new(sizes, None)?.sizes().into());
        }
        if let Some(identity) = cache.identity() {
            self.sizes_sha256 = Some(identity.sizes().into());
            self.sequence_sha256 = identity.sequence().map(str::to_owned);
        }
        Ok(())
    }

    fn validate(&self) -> Result<()> {
        self.coordinate_state
            .parse::<crate::fragment::CoordinateState>()?;
        if let Some(sizes) = &self.sizes_sha256 {
            Identity::decode(sizes.clone(), self.sequence_sha256.clone())?;
        } else if self.sequence_sha256.is_some() {
            return Err(Error::Invalid("missing reference dictionary digest".into()));
        }
        if self.weight_by_support && self.counting == CountingStrategy::Binary
            || self.reference.as_ref().is_some_and(|v| v.is_empty())
            || self
                .sources
                .iter()
                .any(|s| s.sample.is_empty() || s.library.is_empty())
            || self.reference.is_some() == self.sources.is_empty()
        {
            return Err(Error::Invalid("invalid ATAC provenance".into()));
        }
        Ok(())
    }

    pub(crate) fn combine<'a>(
        mut sources: impl Iterator<Item = Option<&'a Self>>,
    ) -> Result<Option<Self>> {
        let mut result = sources.next().flatten().cloned();
        for other in sources {
            match (&mut result, other) {
                (None, None) => {}
                (Some(first), Some(other))
                    if first.counting == other.counting
                        && first.weight_by_support == other.weight_by_support
                        && first.coordinate_state == other.coordinate_state
                        && first.deduplication == other.deduplication
                        && first.reference == other.reference
                        && first.sizes_sha256 == other.sizes_sha256
                        && first.sequence_sha256 == other.sequence_sha256
                        && !first.pseudobulk
                        && !other.pseudobulk =>
                {
                    first.sources.extend_from_slice(&other.sources);
                }
                _ => {
                    return Err(Error::Invalid(
                        "incompatible reference, count units, coordinates or matrix provenance"
                            .into(),
                    ));
                }
            }
        }
        Ok(result)
    }
}

fn axes(
    features: impl IntoIterator<Item = impl std::borrow::Borrow<Feature>>,
    columns: &[String],
) -> (String, String) {
    let mut rows = Sha256::new();
    let mut cols = Sha256::new();
    for item in features {
        let f: &Feature = std::borrow::Borrow::borrow(&item);
        rows.update(f.id.as_bytes());
        rows.update([0]);
        rows.update(f.contig.as_bytes());
        rows.update([0]);
        rows.update(f.start.to_le_bytes());
        rows.update(f.end.to_le_bytes());
    }
    for c in columns {
        cols.update(c.as_bytes());
        cols.update([0]);
    }
    (finish(rows), finish(cols))
}

fn parameters(dir: &Path) -> Result<Option<String>> {
    match File::open(dir.join("tfidf_parameters.tsv")) {
        Ok(mut f) => {
            use std::io::Read;
            let mut hash = Sha256::new();
            let mut buf = [0_u8; 8192];
            loop {
                let n = f.read(&mut buf)?;
                if n == 0 {
                    break;
                }
                hash.update(&buf[..n]);
            }
            Ok(Some(finish(hash)))
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(e.into()),
    }
}

pub(crate) fn write(
    dir: &Path,
    features: impl IntoIterator<Item = impl std::borrow::Borrow<Feature>>,
    columns: &[String],
    state: &str,
    provenance: Option<&Provenance>,
) -> Result<()> {
    let (features_sha256, columns_sha256) = axes(features, columns);
    let manifest = Manifest {
        schema_version: 1,
        producer: concat!("kira-atac/", env!("CARGO_PKG_VERSION")).into(),
        matrix_state: state.into(),
        orientation: "features_by_columns".into(),
        coordinates: "zero_based_half_open".into(),
        features_sha256,
        columns_sha256,
        tfidf_parameters_sha256: parameters(dir)?,
        provenance: provenance.cloned(),
    };
    let mut file = BufWriter::new(File::create(dir.join(FILE))?);
    serde_json::to_writer_pretty(&mut file, &manifest).map_err(numeric_error)?;
    writeln!(file)?;
    file.flush()?;
    Ok(())
}

pub(crate) fn read(
    dir: &Path,
    features: &[Feature],
    columns: &[String],
    state: &str,
) -> Result<Option<Provenance>> {
    let file = match File::open(dir.join(FILE)) {
        Ok(f) => f,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(e.into()),
    };
    let m: Manifest = serde_json::from_reader(BufReader::new(file)).map_err(numeric_error)?;
    if m.schema_version != 1
        || m.producer.is_empty()
        || m.matrix_state != state
        || m.orientation != "features_by_columns"
        || m.coordinates != "zero_based_half_open"
        || (m.features_sha256, m.columns_sha256) != axes(features, columns)
        || m.tfidf_parameters_sha256 != parameters(dir)?
        || (state == "raw_counts" && m.tfidf_parameters_sha256.is_some())
    {
        return Err(Error::Invalid(
            "MEX axes, state or parameters disagree with matrix metadata".into(),
        ));
    }
    if let Some(p) = &m.provenance {
        p.validate()?;
    }
    Ok(m.provenance)
}
