//! Deterministic external sorting for fragment files.

use std::{
    cmp::Ordering,
    collections::BinaryHeap,
    fs::{self, File},
    io::{BufRead, BufReader, BufWriter, Read, Write},
    path::{Path, PathBuf},
};

use tempfile::{Builder, TempDir};

use crate::{
    Error, Result,
    fragment::{Fragment, Strand, sort},
};

const FAN_IN: usize = 16;

/// Write coordinate-sorted fragments, optionally summing support on identical keys.
///
/// The run target accounts for fragment records and their string capacities. At
/// least one record is accepted per run, and allocation spare capacity and
/// buffered I/O add overhead. The merge opens no more than 16 input runs at once.
/// Scratch is removed automatically, including when parsing or writing fails.
/// A writer can contain a partial result if an error occurs during output.
pub fn write_sorted(
    records: impl IntoIterator<Item = Result<Fragment>>,
    writer: impl Write,
    run_bytes: usize,
    scratch_parent: Option<&Path>,
    collapse: bool,
) -> Result<()> {
    write_sorted_counted(records, writer, run_bytes, scratch_parent, collapse).map(|_| ())
}

/// Sort fragments and return the number of rows written.
pub fn write_sorted_counted(
    records: impl IntoIterator<Item = Result<Fragment>>,
    writer: impl Write,
    run_bytes: usize,
    scratch_parent: Option<&Path>,
    collapse: bool,
) -> Result<u64> {
    with_sorted(records, run_bytes, scratch_parent, |sorted| {
        write_fragments(sorted, writer, collapse)
    })
}

/// Supply the sorted stream directly to a consumer while scratch runs exist.
pub(crate) fn with_sorted<T>(
    records: impl IntoIterator<Item = Result<Fragment>>,
    run_bytes: usize,
    scratch_parent: Option<&Path>,
    consume: impl FnOnce(&mut dyn Iterator<Item = Result<Fragment>>) -> Result<T>,
) -> Result<T> {
    if run_bytes == 0 {
        return Err(Error::Invalid(
            "fragment sort run size must be positive".into(),
        ));
    }

    let mut chunk = Vec::new();
    let mut used = 0usize;
    let mut scratch = None;
    let mut run_count = 0usize;
    for record in records {
        let fragment = record?;
        fragment.validate()?;
        let bytes = std::mem::size_of::<Fragment>()
            .saturating_add(fragment.contig.capacity())
            .saturating_add(fragment.barcode.capacity());
        if !chunk.is_empty() && bytes > run_bytes.saturating_sub(used) {
            if scratch.is_none() {
                scratch = Some(create_scratch(scratch_parent)?);
            }
            let directory = scratch.as_ref().expect("scratch directory created").path();
            run_count = spill(&mut chunk, directory, run_count)?;
            chunk.clear();
            used = 0;
        }
        used = used.saturating_add(bytes);
        chunk.push(fragment);
    }

    let Some(scratch) = scratch else {
        sort(&mut chunk);
        return consume(&mut chunk.into_iter().map(Ok));
    };
    let directory = scratch.path();
    run_count = spill(&mut chunk, directory, run_count)?;
    drop(chunk);

    let mut pass = 0;
    while run_count > FAN_IN {
        for (output, start) in (0..run_count).step_by(FAN_IN).enumerate() {
            let end = start.saturating_add(FAN_IN).min(run_count);
            let input_paths = || (start..end).map(|run| run_path(directory, pass, run));
            let merged = MergeRuns::open(input_paths())?;
            let mut output = binary_writer(&run_path(directory, pass + 1, output))?;
            for record in merged {
                write_binary(&mut output, &record?)?;
            }
            output.flush()?;
            for path in input_paths() {
                fs::remove_file(path)?;
            }
        }
        run_count = run_count.div_ceil(FAN_IN);
        pass += 1;
    }
    let mut final_runs = MergeRuns::open((0..run_count).map(|run| run_path(directory, pass, run)))?;
    consume(&mut final_runs)
}

fn create_scratch(parent: Option<&Path>) -> Result<TempDir> {
    let mut builder = Builder::new();
    builder.prefix("kira-atac-sort-");
    let directory = match parent {
        Some(path) => builder.tempdir_in(path)?,
        None => builder.tempdir()?,
    };
    Ok(directory)
}

fn run_path(directory: &Path, pass: usize, run: usize) -> PathBuf {
    directory.join(format!("{pass}-{run}.bin"))
}

fn binary_writer(path: &Path) -> Result<BufWriter<File>> {
    Ok(BufWriter::new(File::create_new(path)?))
}

fn spill(chunk: &mut [Fragment], directory: &Path, run: usize) -> Result<usize> {
    let run_count = run
        .checked_add(1)
        .ok_or_else(|| Error::Invalid("fragment sort run count exceeds supported range".into()))?;
    sort(chunk);
    crate::resources::check_rss()?;
    let mut writer = binary_writer(&run_path(directory, 0, run))?;
    for record in chunk {
        write_binary(&mut writer, record)?;
    }
    writer.flush()?;
    Ok(run_count)
}

// Scratch records reuse the fragment field types and preserve them losslessly
// between merge passes. This encoding is internal to one sort invocation.
fn write_binary(mut writer: impl Write, fragment: &Fragment) -> Result<()> {
    crate::resources::charge(41 + fragment.contig.len() as u64 + fragment.barcode.len() as u64)?;
    for value in [
        fragment.contig.len() as u64,
        fragment.barcode.len() as u64,
        fragment.start,
        fragment.end,
        fragment.support,
    ] {
        writer.write_all(&value.to_le_bytes())?;
    }
    let strand = match fragment.strand {
        None => 0,
        Some(Strand::Forward) => 1,
        Some(Strand::Reverse) => 2,
    };
    writer.write_all(&[strand])?;
    writer.write_all(fragment.contig.as_bytes())?;
    writer.write_all(fragment.barcode.as_bytes())?;
    Ok(())
}

fn read_binary(reader: &mut impl BufRead) -> Result<Option<Fragment>> {
    if reader.fill_buf()?.is_empty() {
        return Ok(None);
    }
    let mut values = [0u64; 5];
    for value in &mut values {
        let mut bytes = [0; 8];
        reader.read_exact(&mut bytes)?;
        *value = u64::from_le_bytes(bytes);
    }
    let [contig_len, barcode_len, start, end, support] = values;
    let mut strand = [0; 1];
    reader.read_exact(&mut strand)?;
    let strand = match strand[0] {
        0 => None,
        1 => Some(Strand::Forward),
        2 => Some(Strand::Reverse),
        _ => {
            return Err(Error::Invalid(
                "invalid strand in a fragment sort run".into(),
            ));
        }
    };
    Ok(Some(Fragment {
        contig: read_string(reader, contig_len)?,
        start,
        end,
        barcode: read_string(reader, barcode_len)?,
        support,
        strand,
    }))
}

fn read_string(reader: &mut impl Read, len: u64) -> Result<String> {
    let len = usize::try_from(len)
        .map_err(|_| Error::Invalid("string size exceeds supported range in a sort run".into()))?;
    let mut bytes = Vec::new();
    bytes
        .try_reserve_exact(len)
        .map_err(|_| Error::Invalid("cannot allocate a string from a fragment sort run".into()))?;
    bytes.resize(len, 0);
    reader.read_exact(&mut bytes)?;
    String::from_utf8(bytes)
        .map_err(|_| Error::Invalid("invalid UTF-8 in a fragment sort run".into()))
}

struct RunHead {
    row: Fragment,
    input: usize,
}

impl Ord for RunHead {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .row
            .cmp_key(&self.row)
            .then_with(|| other.row.support.cmp(&self.row.support))
            .then_with(|| other.input.cmp(&self.input))
    }
}

impl PartialOrd for RunHead {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for RunHead {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for RunHead {}

struct MergeRuns {
    inputs: Vec<BufReader<File>>,
    heads: BinaryHeap<RunHead>,
    failed: bool,
}

impl MergeRuns {
    fn open(paths: impl IntoIterator<Item = PathBuf>) -> Result<Self> {
        let mut inputs = Vec::with_capacity(FAN_IN);
        let mut heads = BinaryHeap::with_capacity(FAN_IN);
        for path in paths {
            let mut reader = BufReader::new(File::open(path)?);
            if let Some(row) = read_binary(&mut reader)? {
                heads.push(RunHead {
                    row,
                    input: inputs.len(),
                });
            }
            inputs.push(reader);
        }
        Ok(Self {
            inputs,
            heads,
            failed: false,
        })
    }
}

impl Iterator for MergeRuns {
    type Item = Result<Fragment>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.failed {
            return None;
        }
        let RunHead { row, input } = self.heads.pop()?;
        match read_binary(&mut self.inputs[input]) {
            Ok(Some(row)) => self.heads.push(RunHead { row, input }),
            Ok(None) => {}
            Err(error) => {
                self.failed = true;
                return Some(Err(error));
            }
        }
        Some(Ok(row))
    }
}

fn write_fragments(
    records: impl Iterator<Item = Result<Fragment>>,
    mut writer: impl Write,
    collapse: bool,
) -> Result<u64> {
    let mut written = 0;
    if collapse {
        let mut current: Option<Fragment> = None;
        for record in records {
            let record = record?;
            if let Some(previous) = &mut current
                && previous.cmp_key(&record).is_eq()
            {
                previous.support =
                    previous
                        .support
                        .checked_add(record.support)
                        .ok_or_else(|| {
                            Error::Invalid("read support overflow during deduplication".into())
                        })?;
                continue;
            }
            if let Some(previous) = current.replace(record) {
                previous.write_tsv(&mut writer)?;
                written += 1;
            }
        }
        if let Some(previous) = current {
            previous.write_tsv(&mut writer)?;
            written += 1;
        }
    } else {
        for record in records {
            record?.write_tsv(&mut writer)?;
            written += 1;
        }
    }
    writer.flush()?;
    Ok(written)
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::*;
    use crate::fragment::FragmentReader;

    fn row(start: u64, support: u64, strand: Option<Strand>) -> Fragment {
        Fragment {
            contig: "chr1".into(),
            start,
            end: start + 1,
            barcode: "cell".into(),
            support,
            strand,
        }
    }

    fn decoded(output: Vec<u8>) -> Vec<Fragment> {
        FragmentReader::new(Cursor::new(output))
            .unwrap()
            .collect::<Result<Vec<_>>>()
            .unwrap()
    }

    #[test]
    fn sorts_multiple_merge_passes_and_deduplicates_across_them() {
        let scratch = tempfile::tempdir().unwrap();
        // Each row becomes its own run. More than 16 squared runs exercises two
        // intermediate merge passes, with equal keys remaining until the final merge.
        let records = (0..259).rev().map(|start| row(start, 1, None)).chain([
            row(1, 9, None),
            row(1, 6, Some(Strand::Reverse)),
            row(1, 2, None),
        ]);
        let mut output = Vec::new();
        write_sorted(
            records.clone().map(Ok),
            &mut output,
            1,
            Some(scratch.path()),
            false,
        )
        .unwrap();
        let mut expected: Vec<_> = (0..259).map(|start| row(start, 1, None)).collect();
        expected.splice(
            2..2,
            [
                row(1, 2, None),
                row(1, 9, None),
                row(1, 6, Some(Strand::Reverse)),
            ],
        );
        assert_eq!(decoded(output), expected);
        assert_eq!(fs::read_dir(scratch.path()).unwrap().count(), 0);

        let mut output = Vec::new();
        write_sorted(records.map(Ok), &mut output, 1, Some(scratch.path()), true).unwrap();
        expected.splice(1..4, [row(1, 12, None)]);
        assert_eq!(decoded(output), expected);
        assert_eq!(fs::read_dir(scratch.path()).unwrap().count(), 0);
    }

    #[test]
    fn rejects_overflow_across_runs_and_cleans_up() {
        let scratch = tempfile::tempdir().unwrap();
        let mut output = Vec::new();
        let error = write_sorted(
            [row(0, u64::MAX, None), row(0, 1, None)]
                .into_iter()
                .map(Ok),
            &mut output,
            1,
            Some(scratch.path()),
            true,
        )
        .unwrap_err();
        assert!(error.to_string().contains("read support overflow"));
        assert!(output.is_empty());
        assert_eq!(fs::read_dir(scratch.path()).unwrap().count(), 0);
    }

    #[test]
    fn in_memory_path_requires_no_scratch_and_uses_identical_tie_order() {
        let scratch = tempfile::tempdir().unwrap();
        let missing = scratch.path().join("missing");
        let records = [
            row(0, 3, Some(Strand::Forward)),
            row(0, 2, None),
            row(0, 1, None),
        ];
        let mut output = Vec::new();
        write_sorted(
            records.into_iter().map(Ok),
            &mut output,
            4096,
            Some(&missing),
            false,
        )
        .unwrap();
        assert_eq!(
            decoded(output),
            [
                row(0, 1, None),
                row(0, 2, None),
                row(0, 3, Some(Strand::Forward))
            ]
        );
    }

    #[test]
    fn input_error_precedes_output_and_removes_spills() {
        let scratch = tempfile::tempdir().unwrap();
        let records = [
            Ok(row(0, 1, None)),
            Ok(row(1, 1, None)),
            Err(Error::Invalid("malformed input".into())),
        ];
        let mut output = Vec::new();
        let error = write_sorted(records, &mut output, 1, Some(scratch.path()), false).unwrap_err();
        assert!(error.to_string().contains("malformed input"));
        assert!(output.is_empty());
        assert_eq!(fs::read_dir(scratch.path()).unwrap().count(), 0);
    }
}
