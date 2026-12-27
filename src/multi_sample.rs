//! Merge raw cell accessibility matrices while keeping sample identities distinct.

use std::{collections::HashMap, io::Write};

use crate::{
    Error, Result,
    fragment::valid_identifier,
    matrix::{AccessibilityMatrix, Feature},
};

#[derive(Debug)]
pub struct MergedMatrix {
    pub matrix: AccessibilityMatrix,
    origins: Vec<BarcodeOrigin>,
    samples: Vec<String>,
    libraries: Vec<(String, String)>,
}

#[derive(Debug)]
struct BarcodeOrigin {
    sample: usize,
    original: String,
}

impl MergedMatrix {
    /// Write identifiers in the same order as the merged matrix columns.
    pub fn write_barcodes(&self, mut writer: impl Write) -> Result<()> {
        writeln!(
            writer,
            "barcode\tsample_id\toriginal_barcode\tlibrary_id\tnamespace"
        )?;
        for (barcode, origin) in self.matrix.barcodes().iter().zip(&self.origins) {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}",
                barcode,
                self.samples[origin.sample],
                origin.original,
                self.libraries[origin.sample].0,
                self.libraries[origin.sample].1
            )?;
        }
        Ok(())
    }
}

/// Concatenate independent samples with exact integer counts.
///
/// Output rows sort by feature ID. Output columns sort by sample ID and their
/// original barcode. Each output barcode is the sample ID, a colon, and the
/// original barcode. Percent and colon in the sample ID are written as %25 and
/// %3A, so barcodes containing either character are unambiguous.
///
/// All inputs must describe the same reference assembly, feature set, and
/// counting units. The matrix representation can verify feature IDs and
/// intervals, and compares supplied provenance. Legacy inputs lack reference evidence.
pub fn merge<'a>(
    inputs: impl IntoIterator<Item = (&'a str, &'a AccessibilityMatrix)>,
) -> Result<MergedMatrix> {
    let mut inputs: Vec<_> = inputs.into_iter().collect();
    inputs.sort_unstable_by_key(|&(sample, _)| sample);
    let Some(&(_, first)) = inputs.first() else {
        return Err(Error::Invalid(
            "at least one sample matrix is required".into(),
        ));
    };
    if inputs.iter().any(|&(sample, _)| !valid_identifier(sample)) {
        return Err(Error::Invalid("invalid sample ID in matrix merge".into()));
    }
    for pair in inputs.windows(2) {
        if pair[0].0 == pair[1].0 {
            return Err(Error::Invalid(format!(
                "duplicate sample ID in matrix merge: {}",
                pair[0].0
            )));
        }
    }

    let mut provenance =
        crate::provenance::Provenance::combine(inputs.iter().map(|(_, m)| m.provenance()))?;
    if let Some(p) = &mut provenance {
        p.attach_runs(inputs.iter().map(|(_, m)| m.barcodes().len()).collect())?;
    }
    let mut features = first.features().to_vec();
    features.sort_unstable_by(|a, b| a.id.cmp(&b.id));
    let feature_ids: HashMap<&str, usize> = features
        .iter()
        .enumerate()
        .map(|(row, feature)| (feature.id.as_str(), row))
        .collect();

    let mut samples = Vec::with_capacity(inputs.len());
    let mut libraries = Vec::new();
    let mut barcodes = Vec::new();
    let mut origins = Vec::new();
    let mut offsets = vec![0];
    let mut rows = Vec::new();
    let mut counts = Vec::new();
    let mut entries = Vec::new();
    for (sample_index, (sample, matrix)) in inputs.into_iter().enumerate() {
        let feature_order = match_features(sample, matrix.features(), &features, &feature_ids)?;
        let encoded = sample.replace('%', "%25").replace(':', "%3A");
        // Namespaces disambiguate barcodes. Replicates use original biological sample IDs.
        let biological = matrix
            .provenance()
            .map(|p| p.sample(0))
            .transpose()?
            .flatten()
            .unwrap_or(sample);
        samples.push(biological.to_owned());
        libraries.push((
            matrix
                .provenance()
                .and_then(|p| p.single_library())
                .unwrap_or("NA")
                .to_owned(),
            sample.to_owned(),
        ));
        let mut ordered_columns: Vec<_> = (0..matrix.barcodes().len()).collect();
        ordered_columns.sort_unstable_by_key(|&column| &matrix.barcodes()[column]);

        for column in ordered_columns {
            let original = &matrix.barcodes()[column];
            barcodes.push(format!("{encoded}:{original}"));
            origins.push(BarcodeOrigin {
                sample: sample_index,
                original: original.clone(),
            });

            let (indices, values) = matrix.view().segment(column).expect("valid column");
            entries.clear();
            entries.extend(
                indices
                    .iter()
                    .zip(values)
                    .map(|(&row, &count)| (feature_order[row as usize], count)),
            );
            entries.sort_unstable_by_key(|&(row, _)| row);
            for &(row, count) in &entries {
                rows.push(u32::try_from(row).map_err(crate::matrix::numeric_error)?);
                counts.push(count);
            }
            offsets.push(rows.len() as u64);
        }
    }

    let mut matrix = AccessibilityMatrix::from_compact(features, barcodes, offsets, rows, counts)?;
    matrix.provenance = provenance;
    Ok(MergedMatrix {
        matrix,
        origins,
        samples,
        libraries,
    })
}

fn match_features(
    sample: &str,
    input: &[Feature],
    target: &[Feature],
    ids: &HashMap<&str, usize>,
) -> Result<Vec<usize>> {
    if input.len() != target.len() {
        return Err(Error::Invalid(format!(
            "sample {sample} has {} features, expected {}",
            input.len(),
            target.len()
        )));
    }
    input
        .iter()
        .map(|feature| {
            let row = ids.get(feature.id.as_str()).copied().ok_or_else(|| {
                Error::Invalid(format!(
                    "sample {sample} has unexpected feature {}",
                    feature.id
                ))
            })?;
            if &target[row] != feature {
                return Err(Error::Invalid(format!(
                    "sample {sample} has different coordinates for feature {}",
                    feature.id
                )));
            }
            Ok(row)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn peak(id: &str, start: u64) -> Feature {
        Feature {
            id: id.into(),
            contig: "chr1".into(),
            start,
            end: start + 10,
        }
    }

    fn fixture(features: Vec<Feature>, counts: &[(&str, &[u64])]) -> AccessibilityMatrix {
        let mut barcodes = Vec::new();
        let mut offsets = vec![0];
        let mut indices = Vec::new();
        let mut values = Vec::new();
        for &(barcode, column) in counts {
            barcodes.push(barcode.to_owned());
            for (row, &value) in column.iter().enumerate() {
                if value > 0 {
                    indices.push(row);
                    values.push(value);
                }
            }
            offsets.push(indices.len());
        }
        AccessibilityMatrix::from_csc(features, barcodes, offsets, indices, values).unwrap()
    }

    #[test]
    fn merge_matches_permuted_features_by_identity_and_keeps_shared_barcodes_distinct() {
        let ab = vec![peak("first", 10), peak("second", 30)];
        let ba = vec![peak("second", 30), peak("first", 10)];
        let left = fixture(ab, &[("G", &[7, 3]), ("A", &[0, u64::MAX])]);
        let right = fixture(ba, &[("A", &[2, 11])]);

        let merged = merge([("sample2", &right), ("sample1", &left)]).unwrap();
        let reverse = merge([("sample1", &left), ("sample2", &right)]).unwrap();
        assert_eq!(merged.matrix, reverse.matrix);
        assert_eq!(
            merged.matrix.barcodes(),
            ["sample1:A", "sample1:G", "sample2:A"]
        );
        assert_eq!(merged.matrix.column_offsets(), [0, 1, 3, 5]);
        assert_eq!(merged.matrix.row_indices(), [1, 0, 1, 0, 1]);
        assert_eq!(merged.matrix.values(), [u64::MAX, 7, 3, 11, 2]);

        let mut output = Vec::new();
        merged.write_barcodes(&mut output).unwrap();
        assert_eq!(
            output,
            b"barcode\tsample_id\toriginal_barcode\tlibrary_id\tnamespace\nsample1:A\tsample1\tA\tNA\tsample1\nsample1:G\tsample1\tG\tNA\tsample1\nsample2:A\tsample2\tA\tNA\tsample2\n"
        );
    }

    #[test]
    fn namespace_delimiters_do_not_collide_with_barcodes_or_literal_escapes() {
        let one = fixture(vec![peak("x", 0)], &[("b:c", &[14])]);
        let two = fixture(vec![peak("x", 0)], &[("c", &[19])]);
        let merged = merge([("a", &one), ("a:b", &two), ("a%3Ab", &two)]).unwrap();
        assert_eq!(merged.matrix.barcodes(), ["a:b:c", "a%253Ab:c", "a%3Ab:c"]);
    }

    #[test]
    fn rejects_repeated_sample_ids_and_changed_feature_coordinates() {
        let left = fixture(vec![peak("x", 0)], &[("A", &[14])]);
        let right = fixture(vec![peak("x", 1)], &[("B", &[19])]);
        let error = merge([("sample", &left), ("sample", &right)]).unwrap_err();
        assert!(error.to_string().contains("duplicate sample ID"));
        let error = merge([("left", &left), ("right", &right)]).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("different coordinates for feature x")
        );
    }
}
