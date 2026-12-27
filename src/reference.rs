//! Canonical reference identity and checks for incompatible contig dictionaries.

use crate::{Error, Result, cache::Cache};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, HashSet},
    io::BufRead,
};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Identity {
    sizes: String,
    sequence: Option<String>,
}

fn invalid(s: &str) -> Error {
    Error::Invalid(s.into())
}

pub(crate) fn finish(hash: Sha256) -> String {
    use std::fmt::Write;
    let mut s = String::with_capacity(64);
    for byte in hash.finalize() {
        write!(&mut s, "{byte:02x}").unwrap();
    }
    s
}

fn digest(records: BTreeMap<&str, u64>) -> String {
    let mut hash = Sha256::new();
    for (name, length) in records {
        hash.update(name.as_bytes());
        hash.update([0]);
        hash.update(length.to_le_bytes());
    }
    finish(hash)
}

impl Identity {
    pub fn sizes(&self) -> &str {
        &self.sizes
    }
    pub fn sequence(&self) -> Option<&str> {
        self.sequence.as_deref()
    }

    pub(crate) fn decode(sizes: String, sequence: Option<String>) -> Result<Self> {
        for s in std::iter::once(&sizes).chain(sequence.iter()) {
            if s.len() != 64
                || !s
                    .bytes()
                    .all(|v| v.is_ascii_hexdigit() && !v.is_ascii_uppercase())
            {
                return Err(invalid("invalid reference SHA-256"));
            }
        }
        Ok(Self { sizes, sequence })
    }

    pub fn new(sizes: &[(String, u64)], fasta: Option<&mut dyn BufRead>) -> Result<Self> {
        let lengths: BTreeMap<_, _> = sizes.iter().map(|(name, n)| (name.as_str(), *n)).collect();
        if lengths.len() != sizes.len() || lengths.is_empty() || lengths.values().any(|&n| n == 0) {
            return Err(invalid("invalid reference dictionary"));
        }
        let sequence = if let Some(reader) = fasta {
            let mut seen = BTreeMap::new();
            let mut current = None;
            for line in reader.lines() {
                let line = line?;
                if let Some(header) = line.strip_prefix('>') {
                    let name = header
                        .split_ascii_whitespace()
                        .next()
                        .ok_or_else(|| invalid("missing FASTA identifier"))?;
                    if !lengths.contains_key(name)
                        || seen
                            .insert(name.to_owned(), (0_u64, Sha256::new()))
                            .is_some()
                    {
                        return Err(invalid("unexpected or repeated FASTA contig"));
                    }
                    current = seen.get_mut(name);
                } else if !line.is_empty() {
                    let (length, hash) = current
                        .as_mut()
                        .ok_or_else(|| invalid("missing FASTA header"))?;
                    if !line
                        .bytes()
                        .all(|c| b"ACGTRYSWKMBDHVN".contains(&c.to_ascii_uppercase()))
                    {
                        return Err(invalid("invalid genomic FASTA sequence"));
                    }
                    *length += line.len() as u64;
                    hash.update(line.to_ascii_uppercase());
                }
            }
            if seen.len() != lengths.len() {
                return Err(invalid("FASTA contigs differ from genome sizes"));
            }
            let mut hash = Sha256::new();
            for (name, (n, bases)) in seen {
                if lengths[name.as_str()] != n {
                    return Err(invalid("FASTA length differs from genome sizes"));
                }
                hash.update(name.as_bytes());
                hash.update([0]);
                hash.update(bases.finalize());
            }
            Some(finish(hash))
        } else {
            None
        };
        Ok(Self {
            sizes: digest(lengths),
            sequence,
        })
    }
}

pub fn check_sizes(cache: &Cache, sizes: &[(String, u64)]) -> Result<()> {
    if let Some(id) = cache.identity()
        && id.sizes != Identity::new(sizes, None)?.sizes
    {
        return Err(invalid(
            "genome sizes disagree with the reference used for import",
        ));
    }
    Ok(())
}

/// Report unrepresented contigs without scanning the fragments again.
pub fn check_overlap<'a>(
    cache: &Cache,
    names: impl IntoIterator<Item = &'a str>,
    source: &str,
) -> Result<()> {
    let names: HashSet<_> = names.into_iter().collect();
    if names.is_empty() || cache.is_empty() {
        return Ok(());
    }
    let mut matched = 0;
    let mut shared = 0;
    for (name, n) in cache.contig_counts() {
        if names.contains(name) {
            matched += n;
            shared += 1;
        }
    }
    if matched == 0 {
        return Err(Error::Invalid(format!(
            "no matching contigs between fragments and {source}. Check assembly and chromosome names"
        )));
    }
    if matched < cache.len() || shared < names.len() {
        eprintln!(
            "warning: {source} lacks contigs for {}/{} fragment rows, {} of {} annotation contigs have no fragments",
            cache.len() - matched,
            cache.len(),
            names.len() - shared,
            names.len()
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn digest_ignores_record_order_case_and_wrapping_but_checks_bases_and_lengths() -> Result<()> {
        let mut sizes = vec![("chr1".into(), 4), ("chr2".into(), 1)];
        let id = Identity::new(&sizes, Some(&mut &b">chr1\naccg\n>chr2\nT\n"[..]))?;
        sizes.reverse();
        assert_eq!(
            id,
            Identity::new(
                &sizes,
                Some(&mut &b">chr2 description\nT\n>chr1\nAC\nCG\n"[..])
            )?
        );
        assert_ne!(
            id,
            Identity::new(&sizes, Some(&mut &b">chr2\nT\n>chr1\nACCA\n"[..]))?
        );
        assert!(Identity::new(&sizes, Some(&mut &b">chr2\nT\n>chr1\nACC\n"[..])).is_err());
        Ok(())
    }
}
