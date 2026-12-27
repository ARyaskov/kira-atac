//! Exact integer aggregation using explicit biological sample identities.

use std::{
    collections::{BTreeMap, HashMap, HashSet},
    io::{BufRead, Write},
};

use crate::{
    Error, Result,
    matrix::{AccessibilityMatrix, data_lines, valid_label},
};

use sha2::{Digest, Sha256};
/// Bind the exact TSV bytes, including row identifiers and column order.
pub fn groups_digest(bytes: &[u8]) -> String {
    crate::reference::finish(Sha256::new().chain_update(bytes))
}

pub struct Metadata {
    headers: Vec<String>,
    rows: HashMap<String, Vec<String>>,
}

impl Metadata {
    pub fn headers(&self) -> &[String] {
        &self.headers
    }

    /// Read a TSV with a named, unique key column. Keep identity and metadata fields together.
    pub fn read(reader: impl BufRead, key: &str) -> Result<Self> {
        let mut rows = data_lines(reader);
        let (_, header) = rows.next().ok_or_else(|| invalid("metadata is empty"))??;
        let headers: Vec<_> = header.split('\t').map(str::to_owned).collect();
        if headers.iter().any(|field| !valid_label(field))
            || headers.iter().collect::<HashSet<_>>().len() != headers.len()
        {
            return Err(invalid("metadata headers must be nonempty and unique"));
        }
        let key_column = headers
            .iter()
            .position(|header| header == key)
            .ok_or_else(|| invalid(format!("metadata is missing the {key} column")))?;
        let mut keyed = HashMap::new();
        for row in rows {
            let (line_number, line) = row?;
            let fields = line.split('\t').map(str::to_owned).collect::<Vec<_>>();
            if fields.len() != headers.len() || !valid_label(&fields[key_column]) {
                return Err(invalid(format!(
                    "metadata line {line_number}: invalid field count or key"
                )));
            }
            if keyed.insert(fields[key_column].clone(), fields).is_some() {
                return Err(invalid(format!(
                    "metadata line {line_number}: duplicate {key}"
                )));
            }
        }
        Ok(Self {
            headers,
            rows: keyed,
        })
    }

    pub fn value(&self, key: &str, column: &str) -> Result<&str> {
        let index = self.column(column)?;
        self.row(key).and_then(|row| value(row, index))
    }

    fn column(&self, name: &str) -> Result<usize> {
        self.headers
            .iter()
            .position(|header| header == name)
            .ok_or_else(|| invalid(format!("metadata is missing the {name} column")))
    }

    fn row(&self, key: &str) -> Result<&[String]> {
        self.rows
            .get(key)
            .map(Vec::as_slice)
            .ok_or_else(|| invalid(format!("metadata is missing a row for {key}")))
    }
}

fn value(row: &[String], index: usize) -> Result<&str> {
    let field = &row[index];
    if !valid_label(field) {
        return Err(invalid(
            "required metadata contains an empty field or control character",
        ));
    }
    Ok(field)
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

pub struct GroupedCounts {
    pub counts: AccessibilityMatrix,
    grouping_columns: Vec<String>,
    groups: Vec<(Vec<String>, usize)>,
    members: Vec<Vec<usize>>,
}

impl GroupedCounts {
    pub fn write_members(
        &self,
        source: &AccessibilityMatrix,
        mut writer: impl Write,
    ) -> Result<()> {
        writeln!(writer, "group_id\tbarcode")?;
        for (group, members) in self.counts.barcodes().iter().zip(&self.members) {
            for &i in members {
                let barcode = source
                    .barcodes()
                    .get(i)
                    .ok_or_else(|| invalid("missing source barcode"))?;
                writeln!(writer, "{group}\t{barcode}")?;
            }
        }
        writer.flush()?;
        Ok(())
    }
    pub fn write_groups(&self, mut writer: impl Write) -> Result<()> {
        writeln!(
            writer,
            "group_id\t{}\tcell_count",
            self.grouping_columns.join("\t")
        )?;
        for (group, (fields, cells)) in self.counts.barcodes().iter().zip(&self.groups) {
            writeln!(writer, "{group}\t{}\t{cells}", fields.join("\t"))?;
        }
        Ok(())
    }
}

/// Aggregate raw feature counts by sample and optional strata. The sample_id
/// field is always part of the key. Group IDs are stable for a fixed set of retained groups.
pub fn aggregate(
    matrix: &AccessibilityMatrix,
    metadata: &Metadata,
    group_by: &[String],
    min_cells: usize,
) -> Result<GroupedCounts> {
    aggregate_assigned(matrix, metadata, group_by, min_cells, false)
}

/// Only independently demultiplexed sample assignments may override library labels.
pub fn aggregate_assigned(
    matrix: &AccessibilityMatrix,
    metadata: &Metadata,
    group_by: &[String],
    min_cells: usize,
    multiplexed: bool,
) -> Result<GroupedCounts> {
    if min_cells == 0 {
        return Err(invalid("minimum cells must be positive"));
    }
    let mut grouping_columns = vec!["sample_id".to_owned()];
    let mut seen = HashSet::new();
    for field in group_by {
        if matches!(field.as_str(), "group_id" | "cell_count" | "barcode") || !seen.insert(field) {
            return Err(invalid(format!(
                "invalid or repeated grouping column: {field}"
            )));
        }
        if field != "sample_id" {
            grouping_columns.push(field.clone());
        }
    }
    let indices = grouping_columns
        .iter()
        .map(|field| metadata.column(field))
        .collect::<Result<Vec<_>>>()?;
    let mut assignments: BTreeMap<Vec<String>, Vec<usize>> = BTreeMap::new();
    for (cell, barcode) in matrix.barcodes().iter().enumerate() {
        let row = metadata.row(barcode)?;
        if !multiplexed
            && let Some(origin) = matrix
                .provenance()
                .map(|p| p.sample(cell))
                .transpose()?
                .flatten()
            && value(row, indices[0])? != origin
        {
            return Err(invalid(format!(
                "sample assignment disagrees with library for {barcode}. Use --multiplexed only with independent demultiplexing"
            )));
        }
        let group = indices
            .iter()
            .map(|&index| value(row, index).map(str::to_owned))
            .collect::<Result<Vec<_>>>()?;
        assignments.entry(group).or_default().push(cell);
    }

    let mut ids = vec![u64::MAX; matrix.barcodes().len()];
    let mut groups = Vec::new();
    let mut members = Vec::new();
    for (key, cells) in assignments {
        if cells.len() >= min_cells {
            for &column in &cells {
                ids[column] = groups.len() as u64;
            }
            groups.push((key, cells.len()));
            members.push(cells);
        }
    }
    if groups.is_empty() {
        return Err(invalid("no pseudobulk groups meet the minimum cell count"));
    }
    // Rejected cells never contribute to an accumulator.
    let (column_offsets, row_indices, values) = if ids.contains(&u64::MAX) {
        let (mut offsets, mut rows, mut values) = (vec![0], Vec::new(), Vec::new());
        for group in &members {
            let mut sums = BTreeMap::<u32, u64>::new();
            for &column in group {
                let (indices, counts) = matrix
                    .view()
                    .segment(column)
                    .expect("validated source column");
                for (&row, &n) in indices.iter().zip(counts) {
                    let sum = sums.entry(row).or_default();
                    *sum = sum
                        .checked_add(n)
                        .ok_or_else(|| invalid("grouped count overflow"))?;
                }
            }
            for (row, n) in sums {
                rows.push(row);
                values.push(n);
            }
            offsets.push(rows.len() as u64);
        }
        (offsets, rows, values)
    } else {
        let grouped = matrix
            .view()
            .group_columns(&ids, groups.len() as u64)
            .map_err(crate::matrix::numeric_error)?;
        let (offsets, rows, values) = grouped.into_parts();
        let rows = rows
            .into_iter()
            .map(|i| u32::try_from(i).map_err(crate::matrix::numeric_error))
            .collect::<Result<Vec<_>>>()?;
        (offsets, rows, values)
    };
    let group_ids = groups
        .iter()
        .map(|(key, _)| {
            let mut hash = Sha256::new();
            for (name, value) in grouping_columns.iter().zip(key) {
                hash.update(name.as_bytes());
                hash.update([0]);
                hash.update(value.as_bytes());
                hash.update([0]);
            }
            format!("group-{}", crate::reference::finish(hash))
        })
        .collect();
    let mut counts = AccessibilityMatrix::from_compact(
        matrix.features().to_vec(),
        group_ids,
        column_offsets,
        row_indices,
        values,
    )?;
    counts.provenance = matrix.provenance().cloned().map(|mut p| {
        p.grouped();
        p
    });
    let mut result = GroupedCounts {
        counts,
        grouping_columns,
        groups,
        members,
    };
    let mut table = Vec::new();
    result.write_groups(&mut table)?;
    if let Some(p) = &mut result.counts.provenance {
        p.groups_sha256 = Some(groups_digest(&table));
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::Feature;

    #[test]
    fn exact_counts_follow_named_sample_identity() {
        let matrix = AccessibilityMatrix::from_csc(
            vec![Feature {
                id: "peak".into(),
                contig: "chr1".into(),
                start: 0,
                end: 4,
            }],
            vec!["A".into(), "B".into(), "C".into()],
            vec![0, 1, 2, 3],
            vec![0, 0, 0],
            vec![16_777_217, 5, 3],
        )
        .unwrap();
        let metadata = Metadata::read(
            b"barcode\tcell_type\tsample_id\nC\tB-cell\tsample-z\nB\tB-cell\tsample-a\nA\tB-cell\tsample-z\n".as_slice(),
            "barcode",
        ).unwrap();
        let result = aggregate(&matrix, &metadata, &["cell_type".into()], 1).unwrap();
        assert_eq!(result.counts.values(), &[5, 16_777_220]);
        assert!(!matrix.widened_indices());
        let mut groups = Vec::new();
        result.write_groups(&mut groups).unwrap();
        assert_eq!(
            str::from_utf8(&groups).unwrap(),
            "group_id\tsample_id\tcell_type\tcell_count\ngroup-a9e0de397aa6557c13971d23f6c54bf660e1785f6490bc4c8434d782c1fcc529\tsample-a\tB-cell\t1\ngroup-a773060c4b1d11b4a4ae11092cacca1124a6a86e2b75e312f8ded9816fdb722c\tsample-z\tB-cell\t2\n"
        );
        assert_eq!(
            aggregate(&matrix, &metadata, &[], 2)
                .unwrap()
                .counts
                .values(),
            &[16_777_220]
        );
    }

    #[test]
    fn excluded_columns_never_overflow_a_sink_group() -> Result<()> {
        let matrix = AccessibilityMatrix::from_compact(
            crate::matrix::read_bed(&b"chr1\t0\t2"[..])?,
            ["a", "b", "c", "d"].map(str::to_owned).to_vec(),
            vec![0, 1, 2, 3, 3],
            vec![0, 0, 0],
            vec![u64::MAX, 1, 4],
        )?;
        let labels = Metadata::read(
            &b"barcode\tsample_id\na\ta\nb\tb\nc\tc\nd\tc\n"[..],
            "barcode",
        )?;
        assert_eq!(aggregate(&matrix, &labels, &[], 2)?.counts.values(), [4]);
        let labels = Metadata::read(
            &b"barcode\tsample_id\na\ta\nb\ta\nc\tc\nd\tc\n"[..],
            "barcode",
        )?;
        assert!(aggregate(&matrix, &labels, &[], 2).is_err());
        Ok(())
    }
}
