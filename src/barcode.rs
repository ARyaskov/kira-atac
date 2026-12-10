//! Exact matching and unambiguous single-substitution correction.

use crate::{Error, Result};
use std::collections::HashSet;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Correction<'a> {
    Exact(&'a str),
    Corrected(&'a str),
    Ambiguous,
    Unrecognized,
    Invalid,
}

pub struct BarcodeWhitelist {
    length: usize,
    sequences: HashSet<String>,
}

impl BarcodeWhitelist {
    /// Build a whitelist of uppercase, unsuffixed DNA sequences of one length.
    pub fn new(values: impl IntoIterator<Item = String>) -> Result<Self> {
        let mut sequences = HashSet::new();
        let mut length = None;
        for sequence in values {
            if sequence.is_empty()
                || !sequence.bytes().all(is_base)
                || length.is_some_and(|length| sequence.len() != length)
            {
                return Err(Error::Invalid(
                    "whitelist must contain equally sized uppercase A/C/G/T barcodes".into(),
                ));
            }
            length = Some(sequence.len());
            sequences.insert(sequence);
        }
        let length = length.ok_or_else(|| Error::Invalid("barcode whitelist is empty".into()))?;
        Ok(Self { length, sequences })
    }

    /// Match the sequence part. Callers can preserve a sample-specific suffix independently.
    pub fn correct(&self, sequence: &str) -> Correction<'_> {
        if sequence.len() != self.length || !sequence.bytes().all(is_base) {
            return Correction::Invalid;
        }
        if let Some(exact) = self.sequences.get(sequence) {
            return Correction::Exact(exact);
        }
        let mut neighbor = sequence.as_bytes().to_vec();
        let mut hit = None;
        for (index, original) in sequence.bytes().enumerate() {
            for base in b"ACGT" {
                if *base == original {
                    continue;
                }
                neighbor[index] = *base;
                let candidate = str::from_utf8(&neighbor).expect("validated ASCII DNA");
                if let Some(value) = self.sequences.get(candidate) {
                    if hit.is_some() {
                        return Correction::Ambiguous;
                    }
                    hit = Some(value.as_str());
                }
            }
            neighbor[index] = original;
        }
        hit.map_or(Correction::Unrecognized, Correction::Corrected)
    }
}

fn is_base(byte: u8) -> bool {
    matches!(byte, b'A' | b'C' | b'G' | b'T')
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_match_precedes_neighbors_and_ties_remain_ambiguous() {
        let whitelist = BarcodeWhitelist::new(["AAAA".into(), "AACC".into()]).unwrap();
        assert_eq!(whitelist.correct("AAAA"), Correction::Exact("AAAA"));
        assert_eq!(whitelist.correct("AAAT"), Correction::Corrected("AAAA"));
        assert_eq!(whitelist.correct("AAAC"), Correction::Ambiguous);
        assert_eq!(whitelist.correct("TTTT"), Correction::Unrecognized);
        assert_eq!(whitelist.correct("AAAN"), Correction::Invalid);
    }
}
