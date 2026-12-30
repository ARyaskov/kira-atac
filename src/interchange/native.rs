//! Native sparse AnnData exchange. The ATAC CSC columns are AnnData CSR rows.
use super::*;
use hdf5_metno::{File as H5, Group, H5Type, Location, types::VarLenUnicode as Text};
use kira_matrix_io::{
    anndata::{
        self,
        AnnDataFormat::{H5ad, Zarr},
    },
    h5ad::{self, MatrixSlot},
};
use std::{collections::HashSet, str::FromStr};
type Native<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;

fn text(value: &str) -> Native<Text> {
    Ok(Text::from_str(value)?)
}
fn attr(node: &Location, key: &str, value: &str) -> Native<()> {
    node.new_attr::<Text>()
        .shape(())
        .create(key)?
        .write_scalar(&text(value)?)?;
    Ok(())
}
fn encoding(node: &Location, kind: &str, version: &str) -> Native<()> {
    attr(node, "encoding-type", kind)?;
    attr(node, "encoding-version", version)
}
fn group(node: &Group, key: &str, kind: &str) -> Native<Group> {
    let g = node.create_group(key)?;
    encoding(&g, kind, "0.1.0")?;
    Ok(g)
}
fn strings<'a>(node: &Group, key: &str, vals: impl Iterator<Item = &'a str>) -> Native<()> {
    let data = vals.map(text).collect::<Native<Vec<_>>>()?;
    let d = node.new_dataset_builder().with_data(&data).create(key)?;
    encoding(&d, "string-array", "0.2.0")
}
fn frame<'a>(
    root: &Group,
    key: &str,
    labels: impl Iterator<Item = &'a str>,
    columns: &[&str],
) -> Native<Group> {
    let g = root.create_group(key)?;
    encoding(&g, "dataframe", "0.2.0")?;
    attr(&g, "_index", "_index")?;
    let names = columns
        .iter()
        .map(|s| text(s))
        .collect::<Native<Vec<_>>>()?;
    g.new_attr_builder()
        .with_data(&names)
        .create("column-order")?;
    strings(&g, "_index", labels)?;
    Ok(g)
}
fn csr<T: H5Type + kira_matrix::Value>(
    parent: &Group,
    key: &str,
    m: SparseView<'_, T>,
) -> Native<()> {
    let g = group(parent, key, "csr_matrix")?;
    g.new_attr_builder()
        .with_data(&[
            i64::try_from(m.shape().cols)?,
            i64::try_from(m.shape().rows)?,
        ])
        .create("shape")?;
    g.new_dataset_builder().with_data(m.data()).create("data")?;
    let indptr = m
        .indptr()
        .iter()
        .copied()
        .map(i64::try_from)
        .collect::<std::result::Result<Vec<_>, _>>()?;
    g.new_dataset_builder()
        .with_data(&indptr)
        .create("indptr")?;
    let indices = g
        .new_dataset::<i64>()
        .shape(m.indices().len())
        .create("indices")?;
    for (i, chunk) in m.indices().chunks(65536).enumerate() {
        let values = chunk.iter().copied().map(i64::from).collect::<Vec<_>>();
        let start = i * 65536;
        indices.write_slice(&values, start..start + values.len())?;
    }
    Ok(())
}
fn table(
    path: &Path,
    key: &str,
    ids: &[String],
    hash: Option<&str>,
) -> Native<(Vec<String>, Vec<Vec<String>>)> {
    let bytes = fs::read(path)?;
    if let Some(expected) = hash {
        use sha2::{Digest, Sha256};
        if crate::reference::finish(Sha256::new().chain_update(&bytes)) != expected {
            return Err("LSI table digest mismatch".into());
        }
    }
    let mut lines = std::str::from_utf8(&bytes)?.lines();
    let mut header = lines.next().ok_or("empty annotation table")?.split('\t');
    if header.next() != Some(key) {
        return Err("unexpected annotation key".into());
    }
    let mut fields = HashSet::new();
    let names = header.map(String::from).collect::<Vec<_>>();
    if names.iter().any(|s| {
        s.is_empty()
            || matches!(s.as_str(), "_index" | "." | "..")
            || s.contains('/')
            || !fields.insert(s)
    }) {
        return Err("invalid annotation header".into());
    }
    let mut rows = std::collections::HashMap::new();
    for line in lines {
        let mut split = line.split('\t');
        let id = split.next().ok_or("missing identifier")?;
        let row = split.map(String::from).collect::<Vec<_>>();
        if id.is_empty() || row.len() != names.len() || rows.insert(id, row).is_some() {
            return Err("duplicate identifier or invalid field count".into());
        }
    }
    if hash.is_some() && rows.len() != ids.len() {
        return Err("unexpected LSI axis".into());
    }
    let ordered = ids
        .iter()
        .map(|s| rows.remove(s.as_str()).ok_or("missing annotation row"))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    Ok((names, ordered))
}
fn write_file(
    opts: &Interchange,
    tmp: &Path,
    m: &AccessibilityMatrix,
    norm: Option<&crate::normalization::NormalizedMatrix>,
) -> Native<()> {
    let dest = tmp.join("matrix.h5ad");
    let file = H5::create(&dest)?;
    encoding(&file, "anndata", "0.1.0")?;
    {
        let layers = group(&file, "layers", "dict")?;
        csr(&layers, "counts", m.view())?;
        if let Some(norm) = norm {
            csr(&layers, "tfidf", norm.view())?;
            csr(&file, "X", norm.view())?;
        } else {
            csr(&file, "X", m.view())?;
        }
        let var = frame(
            &file,
            "var",
            m.features().iter().map(|f| f.id.as_str()),
            &["contig", "start", "end", "feature_type"],
        )?;
        strings(
            &var,
            "contig",
            m.features().iter().map(|f| f.contig.as_str()),
        )?;
        strings(&var, "feature_type", m.features().iter().map(|_| "Peaks"))?;
        for key in ["start", "end"] {
            let data = m
                .features()
                .iter()
                .map(|f| if key == "start" { f.start } else { f.end })
                .collect::<Vec<_>>();
            let ds = var.new_dataset_builder().with_data(&data).create(key)?;
            encoding(&ds, "array", "0.2.0")?;
        }
        let (mut names, mut rows) = if let Some(p) = &opts.obs {
            table(p, "barcode", m.barcodes(), None)?
        } else {
            (vec![], vec![vec![]; m.barcodes().len()])
        };
        let uns = group(&file, "uns", "dict")?;
        let mut entries = vec![(opts.input.join(MANIFEST), "kira_atac_counts")];
        if let Some(dir) = &opts.tfidf {
            entries.push((dir.join(MANIFEST), "kira_atac_tfidf"));
            entries.push((
                dir.join("tfidf_parameters.tsv"),
                "kira_atac_tfidf_parameters",
            ));
        }
        let obsm = group(&file, "obsm", "dict")?;
        let varm = group(&file, "varm", "dict")?;
        for key in ["obsp", "varp"] {
            group(&file, key, "dict")?;
        }
        if let Some(dir) = &opts.lsi {
            let meta = tmp.join("lsi_metadata.json");
            let hashes: serde_json::Value = serde_json::from_slice(&fs::read(&meta)?)?;
            entries.push((meta, "kira_atac_lsi"));
            let features = m
                .features()
                .iter()
                .map(|f| f.id.clone())
                .collect::<Vec<_>>();
            let mut width = None;
            for (g, name, path, idx, labels, digest) in [
                (
                    &obsm,
                    "X_lsi",
                    "embeddings.tsv",
                    "barcode",
                    m.barcodes(),
                    "embeddings_sha256",
                ),
                (
                    &varm,
                    "LSI",
                    "loadings.tsv",
                    "feature_id",
                    features.as_slice(),
                    "loadings_sha256",
                ),
            ] {
                let (cols, values) = table(
                    &dir.join(path),
                    idx,
                    labels,
                    Some(hashes[digest].as_str().ok_or("missing LSI digest")?),
                )?;
                if cols.is_empty()
                    || cols
                        .iter()
                        .enumerate()
                        .any(|(i, x)| x != &format!("LSI{}", i + 1))
                    || width.replace(cols.len()).is_some_and(|w| w != cols.len())
                {
                    return Err("invalid LSI components".into());
                }
                let matrix = values
                    .into_iter()
                    .flatten()
                    .map(|s| s.parse::<f64>())
                    .collect::<std::result::Result<Vec<_>, _>>()?;
                if matrix.iter().any(|x| !x.is_finite()) {
                    return Err("nonfinite LSI value".into());
                }
                let ds = g
                    .new_dataset::<f64>()
                    .shape((labels.len(), cols.len()))
                    .create(name)?;
                ds.write_raw(&matrix)?;
                encoding(&ds, "array", "0.2.0")?;
            }
        }
        for (path, key) in entries {
            if !path.try_exists()? {
                continue;
            }
            let value = fs::read_to_string(path)?;
            if key == "kira_atac_counts" {
                let meta: serde_json::Value = serde_json::from_str(&value)?;
                if let Some([source]) = meta["provenance"]["sources"].as_array().map(Vec::as_slice)
                {
                    for field in ["sample", "library"] {
                        let label = format!("{field}_id");
                        if !names.contains(&label) {
                            names.push(label);
                            for row in &mut rows {
                                row.push(source[field].as_str().ok_or("invalid source")?.into());
                            }
                        }
                    }
                }
            }
            let ds = uns.new_dataset::<Text>().shape(()).create(key)?;
            ds.write_scalar(&text(&value)?)?;
            encoding(&ds, "string", "0.2.0")?;
        }
        let obs = frame(
            &file,
            "obs",
            m.barcodes().iter().map(String::as_str),
            &names.iter().map(String::as_str).collect::<Vec<_>>(),
        )?;
        for (i, key) in names.iter().enumerate() {
            strings(&obs, key, rows.iter().map(|r| r[i].as_str()))?;
        }
    }
    file.close()?;
    crate::resources::check_rss()?;
    if opts.to == Format::H5ad {
        fs::hard_link(dest, &opts.out)?;
    } else {
        crate::resources::charge(fs::metadata(&dest)?.len())?;
        let staged = tmp.join("matrix.zarr");
        anndata::transcode(&dest, H5ad, &staged, Zarr)?;
        crate::resources::check_rss()?;
        fs::rename(staged, &opts.out)?;
    }
    Ok(())
}
pub(super) fn write(
    opts: &Interchange,
    tmp: &Path,
    m: &AccessibilityMatrix,
    norm: Option<&crate::normalization::NormalizedMatrix>,
) -> Result<()> {
    write_file(opts, tmp, m, norm).map_err(numeric_error)
}

fn labels(g: &Group, name: &str, limit: usize) -> Native<Vec<String>> {
    if name.is_empty() || matches!(name, "." | "..") || name.contains('/') {
        return Err("invalid axis field".into());
    }
    if g.loc_type_by_name(name)? == hdf5_metno::LocationType::Group {
        let column = g.group(name)?;
        let kind = column.attr("encoding-type")?.read_scalar::<Text>()?;
        if kind.as_str() == "nullable-string-array" {
            let mut strings = read_strings(&column.dataset("values")?, limit)?;
            let mask = column.dataset("mask")?;
            if mask.shape() != [strings.len()] {
                return Err("string mask length mismatch".into());
            }
            for (value, missing) in strings.iter_mut().zip(mask.read_raw::<bool>()?) {
                if missing {
                    if name != "contig" {
                        return Err("missing axis label".into());
                    }
                    value.clear();
                }
            }
            return Ok(strings);
        }
        if kind.as_str() != "categorical" {
            return Err("expected categorical or nullable string field".into());
        }
        let codes = column.dataset("codes")?;
        if codes.ndim() != 1 || codes.size() > limit {
            return Err("categorical field exceeds axis limit".into());
        }
        let data = column.dataset("categories")?;
        let categories = read_strings(&data, limit)?;
        return codes
            .read_raw::<i64>()?
            .into_iter()
            .map(|i| {
                if i == -1 && name == "contig" {
                    return Ok(String::new());
                }
                categories
                    .get(i as usize)
                    .cloned()
                    .ok_or_else(|| "invalid category code".into())
            })
            .collect();
    }
    read_strings(&g.dataset(name)?, limit)
}
fn read_strings(data: &hdf5_metno::Dataset, limit: usize) -> Native<Vec<String>> {
    if data.ndim() != 1 || data.size() > limit {
        return Err("invalid string axis".into());
    }
    Ok(data
        .read_raw::<Text>()?
        .iter()
        .map(|x| x.as_str().to_owned())
        .collect())
}
fn axis(g: &Group, limit: usize) -> Native<Vec<String>> {
    let key = g.attr("_index")?.read_scalar::<Text>()?;
    labels(g, key.as_str(), limit)
}
fn bounds(g: &Group, key: &str, n: usize) -> Native<Vec<i128>> {
    use hdf5_metno::types::TypeDescriptor;
    let d = g.dataset(key)?;
    if d.shape() != [n] {
        return Err("coordinate axis mismatch".into());
    }
    match d.dtype()?.to_descriptor()? {
        TypeDescriptor::Unsigned(_) => {
            Ok(d.read_raw::<u64>()?.into_iter().map(i128::from).collect())
        }
        TypeDescriptor::Integer(_) => d
            .read_raw::<i64>()?
            .into_iter()
            .map(|v| Ok(i128::from(v)))
            .collect(),
        _ => Err("coordinates must be integers".into()),
    }
}
fn import(opts: &Interchange, tmp: &Path) -> Native<AccessibilityMatrix> {
    let limits = h5ad::H5adLimits {
        max_entries: opts.max_entries,
        max_segments: opts.max_axis,
    };
    let slot = MatrixSlot::Layer("counts");
    let source = if opts.use_x { MatrixSlot::X } else { slot };
    let path = if opts.from == Format::Zarr {
        let shape = kira_matrix_io::zarr::sparse_shape(&opts.input, source, limits)?;
        if shape.rows.max(shape.cols) > opts.max_axis as u64 {
            return Err("Zarr axis exceeds configured limit".into());
        }
        let path = tmp.join("input.h5ad");
        anndata::transcode(&opts.input, Zarr, &path, H5ad)?;
        crate::resources::charge(fs::metadata(&path)?.len())?;
        path
    } else {
        opts.input.clone()
    };
    let f = H5::open(&path)?;
    let var = f.group("var")?;
    let ids = axis(&var, opts.max_axis)?;
    let columns = axis(&f.group("obs")?, opts.max_axis)?;
    let n = ids.len();
    let types = ["feature_type", "feature_types"]
        .into_iter()
        .find(|key| var.link_exists(key))
        .map(|key| labels(&var, key, opts.max_axis))
        .transpose()?;
    if types.as_ref().is_some_and(|t| t.len() != n) {
        return Err("feature type length mismatch".into());
    }
    let mut selected = Vec::new();
    let mut features = Vec::new();
    let coords = if var.link_exists("contig") {
        let contigs = labels(&var, "contig", opts.max_axis)?;
        if contigs.len() != n {
            return Err("contig length mismatch".into());
        }
        Some((contigs, bounds(&var, "start", n)?, bounds(&var, "end", n)?))
    } else {
        None
    };
    for (i, id) in ids.into_iter().enumerate() {
        if types.as_ref().is_some_and(|t| t[i] != "Peaks") {
            continue;
        }
        let (contig, start, end) = if let Some((c, s, e)) = &coords {
            (c[i].clone(), u64::try_from(s[i])?, u64::try_from(e[i])?)
        } else if types.is_some() {
            let (c, span) = id.rsplit_once(':').ok_or("missing peak coordinates")?;
            let (a, b) = span.split_once('-').ok_or("missing peak end")?;
            (c.to_owned(), a.parse()?, b.parse()?)
        } else {
            return Err("missing peak annotation".into());
        };
        selected.push(i as u64);
        features.push((id, contig, start, end));
    }
    if features.is_empty() {
        return Err("no Peaks features".into());
    }
    let read = |slot| -> Native<_> {
        let matrix = integer_counts(h5ad::read_sparse(&path, slot, limits)?)?;
        if matrix.view().shape() != Shape::new(columns.len() as u64, n as u64) {
            return Err("count matrix and annotations disagree".into());
        }
        Ok(matrix)
    };
    let matrix = read(source)?;
    let view = matrix.view().transpose();
    if f.link_exists("uns/kira_atac_counts") {
        if opts.use_x && f.link_exists("layers/counts") {
            let declared = read(slot)?;
            let canonical: SparseMatrix<u64, u64> =
                declared.view().to_layout(matrix.view().layout())?;
            if matrix.view().indptr() != canonical.view().indptr()
                || matrix.view().indices() != canonical.view().indices()
                || matrix.view().data() != canonical.view().data()
            {
                return Err("X differs from declared counts".into());
            }
        }
        let meta = f.dataset("uns/kira_atac_counts")?.read_scalar::<Text>()?;
        fs::write(tmp.join(MANIFEST), meta.as_str())?;
    }
    let counts = if selected.len() == n && view.layout() == Layout::Csc {
        let (offsets, indices, values) = matrix.into_parts();
        (
            offsets,
            indices
                .into_iter()
                .map(u32::try_from)
                .collect::<std::result::Result<Vec<_>, _>>()?,
            values,
        )
    } else {
        let csc: SparseMatrix<u64> = if selected.len() == n {
            view.to_layout(Layout::Csc)?
        } else {
            let cells = (0..columns.len() as u64).collect::<Vec<_>>();
            view.select(&selected, &cells, opts.max_entries)?
                .view()
                .to_layout(Layout::Csc)?
        };
        csc.into_parts()
    };
    let mut m = Axes { features, columns }.into_csc(counts.0, counts.1, counts.2)?;
    m.provenance = provenance::read(tmp, m.features(), m.barcodes(), "raw_counts")?;
    Ok(m)
}
pub(super) fn read(opts: &Interchange, tmp: &Path) -> Result<AccessibilityMatrix> {
    import(opts, tmp).map_err(numeric_error)
}
