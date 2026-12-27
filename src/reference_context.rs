use super::*;
pub(super) fn validate_bounds<'a>(
    fragments: impl IntoIterator<Item = FragmentRef<'a>>,
    sizes: &[(String, u64)],
) -> Result<()> {
    let lengths = sizes
        .iter()
        .map(|(name, length)| (name.as_str(), *length))
        .collect::<std::collections::HashMap<_, _>>();
    for fragment in fragments {
        let length = lengths.get(fragment.contig).ok_or_else(|| {
            invalid(format!(
                "contig {} is missing from genome sizes",
                fragment.contig
            ))
        })?;
        if fragment.end > *length {
            return Err(invalid(format!(
                "fragment {}:{}-{} exceeds contig length {length}",
                fragment.contig, fragment.start, fragment.end
            )));
        }
    }
    Ok(())
}

#[derive(Default)]
pub(super) struct ReferenceContext(std::collections::HashMap<String, String>);

impl ReferenceContext {
    pub(super) fn read(path: Option<&Path>) -> Result<Self> {
        let mut aliases = Self::default();
        let Some(path) = path else { return Ok(aliases) };
        let mut targets = std::collections::HashSet::new();
        for line in input(path)?.lines() {
            let line = line?;
            let (from, to) = line
                .split_once('\t')
                .ok_or_else(|| invalid("expected two tab-separated contig names"))?;
            if from.is_empty()
                || to.is_empty()
                || from == to
                || line.chars().any(|v| v.is_control() && v != '\t')
                || to.contains('\t')
                || aliases.0.insert(from.to_owned(), to.to_owned()).is_some()
                || !targets.insert(to.to_owned())
            {
                return Err(invalid("invalid or non-bijective contig aliases"));
            }
        }
        if aliases.0.keys().any(|x| targets.contains(x)) {
            return Err(invalid("chained contig aliases are ambiguous"));
        }
        Ok(aliases)
    }

    pub(super) fn apply<'a>(&self, names: impl Iterator<Item = &'a mut String>) -> Result<()> {
        if self.0.is_empty() {
            return Ok(());
        }
        let mut seen = std::collections::HashMap::new();
        for name in names {
            let replacement = self.0.get(name).unwrap_or(name);
            if seen
                .get(replacement)
                .is_some_and(|previous| previous != name)
            {
                return Err(invalid(
                    "multiple input contigs map to the same reference contig",
                ));
            }
            seen.entry(replacement.clone())
                .or_insert_with(|| name.clone());
            if let Some(new) = self.0.get(name) {
                name.clone_from(new);
            }
        }
        Ok(())
    }

    pub(super) fn features(&self, path: &Path) -> Result<Vec<matrix::Feature>> {
        let mut features = matrix::read_bed(input(path)?)?;
        self.apply(features.iter_mut().map(|f| &mut f.contig))?;
        Ok(features)
    }
    pub(super) fn bed6(&self, path: &Path) -> Result<Box<dyn BufRead>> {
        if self.0.is_empty() {
            return input(path);
        }
        let mut text = Vec::new();
        let mut seen = std::collections::HashMap::new();
        for line in input(path)?.lines() {
            let line = line?;
            if !line.starts_with('#')
                && line != "contig\tstart\tend\tgene_id\tweight"
                && let Some((name, rest)) = line.split_once('\t')
            {
                let target = self.0.get(name).map_or(name, String::as_str);
                if seen
                    .insert(target.to_string(), name.to_string())
                    .is_some_and(|old| old != name)
                {
                    return Err(invalid("ambiguous gene contig aliases"));
                }
                writeln!(text, "{target}\t{rest}")?;
            } else {
                writeln!(text, "{line}")?;
            }
        }
        Ok(Box::new(io::Cursor::new(text)))
    }
    pub(super) fn tss(&self, path: &Path) -> Result<Vec<qc::TssSite>> {
        let mut sites = qc::read_tss_bed(input(path)?)?;
        self.apply(sites.iter_mut().map(|f| &mut f.contig))?;
        Ok(sites)
    }
}

pub(super) fn identify(sizes: &[(String, u64)], fasta: Option<&Path>) -> Result<Identity> {
    match fasta {
        Some(path) => Identity::new(sizes, Some(&mut input(path)?)),
        None => Identity::new(sizes, None),
    }
}

pub(super) fn mitochondrial(
    cache: &Cache,
    sizes: Option<&[(String, u64)]>,
    names: &[String],
) -> Result<()> {
    for name in names {
        if let Some(sizes) = sizes {
            if !sizes.iter().any(|(c, _)| c == name) {
                return Err(invalid(format!("unknown mitochondrial contig {name}")));
            }
        } else if !cache.contig_counts().any(|(c, _)| c == name) {
            return Err(invalid(format!(
                "unobserved mitochondrial contig {name}. Supply --sizes to verify an empty contig"
            )));
        }
    }
    Ok(())
}

pub(super) fn checked_sizes(cache: &Cache, sizes: &[(String, u64)]) -> Result<()> {
    reference::check_sizes(cache, sizes)?;
    validate_bounds(cache.fragments(), sizes)
}

pub(super) fn check_regions(
    cache: &Cache,
    features: &[matrix::Feature],
    source: &str,
) -> Result<()> {
    reference::check_overlap(cache, features.iter().map(|f| f.contig.as_str()), source)
}

pub(super) fn validate_feature_bounds(
    features: &[matrix::Feature],
    sizes: &[(String, u64)],
) -> Result<()> {
    let bounds = sizes
        .iter()
        .map(|(contig, len)| (contig.as_str(), *len))
        .collect::<std::collections::HashMap<_, _>>();
    for feature in features {
        if bounds
            .get(feature.contig.as_str())
            .is_none_or(|length| feature.end > *length)
        {
            return Err(invalid(format!(
                "feature {} is outside supplied genome sizes",
                feature.id
            )));
        }
    }
    Ok(())
}
