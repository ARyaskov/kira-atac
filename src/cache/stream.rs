use std::{
    collections::HashMap,
    fs::File,
    io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write},
    path::Path,
};

use flate2::CrcWriter;
use tempfile::NamedTempFile;

use super::{
    CacheMetadata, ROW_SIZE, Row, checked_size, encode_label, encode_metadata, invalid,
    strand_code, versioned_header,
};
use crate::{Result, external_sort, fragment::Fragment, reference::Identity};

#[derive(Default)]
struct Dictionary {
    entries: HashMap<String, Label>,
}

struct Label {
    encounter_id: u32,
    count: u64,
}

struct EncodedDictionary {
    bytes: Vec<u8>,
    sorted_ids: Vec<u32>,
    offsets: Vec<u64>,
}

impl Dictionary {
    fn record(&mut self, name: &str) -> Result<u32> {
        if let Some(label) = self.entries.get_mut(name) {
            label.count += 1;
            return Ok(label.encounter_id);
        }
        let encounter_id = u32::try_from(self.entries.len())
            .map_err(|_| invalid("dictionary exceeds 32-bit ID capacity"))?;
        self.entries.insert(
            name.to_owned(),
            Label {
                encounter_id,
                count: 1,
            },
        );
        Ok(encounter_id)
    }

    fn encode(self) -> Result<EncodedDictionary> {
        let mut labels: Vec<_> = self.entries.into_iter().collect();
        labels.sort_unstable_by(|(left, _), (right, _)| left.cmp(right));
        let mut bytes = Vec::new();
        let mut sorted_ids = vec![0; labels.len()];
        let mut offsets = Vec::with_capacity(labels.len() + 1);
        let mut total = 0_u64;
        for (sorted_id, (name, label)) in labels.into_iter().enumerate() {
            encode_label(&mut bytes, &name)?;
            sorted_ids[label.encounter_id as usize] = sorted_id as u32;
            offsets.push(total);
            total += label.count;
        }
        offsets.push(total);
        Ok(EncodedDictionary {
            bytes,
            sorted_ids,
            offsets,
        })
    }
}

#[derive(Default)]
struct RecordIndex {
    rows: usize,
    contigs: Dictionary,
    barcodes: Dictionary,
}

fn spool(
    records: impl Iterator<Item = Result<Fragment>>,
    file: &mut File,
    validate_order: bool,
    collapsed: bool,
) -> Result<RecordIndex> {
    let mut index = RecordIndex::default();
    let mut writer = BufWriter::new(file);
    let mut last_fragment: Option<Fragment> = None;
    let mut last_contig = None;
    let mut maximum_end = 0;
    for (ordinal, record) in records.enumerate() {
        crate::resources::checkpoint(ordinal)?;
        let fragment = record?;
        if validate_order {
            fragment.validate()?;
            if last_fragment.as_ref().is_some_and(|last| {
                last.cmp_key(&fragment)
                    .then_with(|| last.support.cmp(&fragment.support))
                    .is_gt()
            }) {
                return Err(invalid("fragment rows are out of sorted input order"));
            }
        }
        if collapsed
            && last_fragment
                .as_ref()
                .is_some_and(|last| last.cmp_key(&fragment).is_eq())
        {
            return Err(invalid("repeated fragment in declared collapsed library"));
        }
        index.rows = index
            .rows
            .checked_add(1)
            .ok_or_else(|| invalid("cache row count overflow"))?;
        let contig = index.contigs.record(&fragment.contig)?;
        let barcode = index.barcodes.record(&fragment.barcode)?;
        if last_contig != Some(contig) {
            maximum_end = 0;
            last_contig = Some(contig);
        }
        maximum_end = maximum_end.max(fragment.end);
        let row = Row {
            start: fragment.start,
            end: fragment.end,
            support: fragment.support,
            maximum_end,
            contig,
            barcode,
            strand: strand_code(fragment.strand),
            reserved: [0; 7],
        };
        crate::resources::charge(ROW_SIZE as u64)?;
        writer.write_all(&row.encode())?;
        if validate_order || collapsed {
            last_fragment = Some(fragment);
        }
    }
    writer.flush()?;
    Ok(index)
}

// Buffer assignments and write contiguous posting slots together. Scratch
// postings are subsequently read sequentially when finalizing the checksum.
struct Postings {
    file: BufWriter<File>,
    assignments: Vec<(u64, u64)>,
    limit: usize,
}

impl Postings {
    fn new(file: File, memory_bytes: usize, rows: usize) -> Self {
        let limit = (memory_bytes / std::mem::size_of::<(u64, u64)>())
            .clamp(1, 1 << 20)
            .min(rows.max(1));
        Self {
            file: BufWriter::new(file),
            assignments: Vec::new(),
            limit,
        }
    }

    fn push(&mut self, slot: u64, row: usize) -> Result<()> {
        if self.assignments.len() == self.assignments.capacity() {
            let capacity = self.assignments.capacity().max(1);
            self.assignments
                .try_reserve_exact(capacity.min(self.limit - self.assignments.len()))
                .map_err(|_| invalid("cannot allocate a posting buffer"))?;
        }
        self.assignments.push((slot, row as u64));
        if self.assignments.len() == self.limit {
            self.write_block()?;
        }
        Ok(())
    }

    fn write_block(&mut self) -> Result<()> {
        self.assignments.sort_unstable();
        let mut next_slot = None;
        for (slot, row) in self.assignments.drain(..) {
            if next_slot != Some(slot) {
                self.file.seek(SeekFrom::Start(slot * 8))?;
            }
            self.file.write_all(&row.to_le_bytes())?;
            next_slot = Some(slot + 1);
        }
        Ok(())
    }

    fn finish(mut self, length: usize, writer: &mut impl Write) -> Result<()> {
        self.write_block()?;
        self.file.flush()?;
        self.file.rewind()?;
        if io::copy(&mut self.file.get_mut().take(length as u64), writer)? != length as u64 {
            return Err(invalid("truncated cache posting scratch file"));
        }
        Ok(())
    }
}

pub(super) fn write(
    path: &Path,
    metadata: &CacheMetadata,
    fragments: impl IntoIterator<Item = Result<Fragment>>,
    identity: Option<&Identity>,
    memory_bytes: usize,
    sorted: bool,
    status: super::Deduplication,
) -> Result<()> {
    if memory_bytes == 0 {
        return Err(invalid("cache sort memory must be positive"));
    }
    let metadata_bytes = encode_metadata(metadata, identity)?;
    let parent = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut records = tempfile::tempfile_in(parent)?;
    let collapsed = status == super::Deduplication::Collapsed;
    let index = if sorted {
        spool(fragments.into_iter(), &mut records, true, collapsed)?
    } else {
        external_sort::with_sorted(fragments, memory_bytes, Some(parent), |ordered| {
            spool(ordered, &mut records, false, collapsed)
        })?
    };
    let contigs = index.contigs.encode()?;
    let barcodes = index.barcodes.encode()?;
    let posting_bytes = checked_size(index.rows, 8)?;
    crate::resources::charge(posting_bytes as u64)?;
    let lengths = [
        metadata_bytes.len(),
        contigs.bytes.len(),
        barcodes.bytes.len(),
        checked_size(index.rows, ROW_SIZE)?,
        checked_size(barcodes.offsets.len(), 8)?,
        posting_bytes,
    ];
    let mut temporary = NamedTempFile::new_in(parent)?;
    {
        let mut writer = CrcWriter::new(BufWriter::new(temporary.as_file_mut()));
        let mut header = versioned_header(metadata.coordinate_state, lengths, identity.is_some())?;
        header[15] = match status {
            super::Deduplication::Unknown => 0,
            super::Deduplication::Collapsed => 1,
            super::Deduplication::Uncollapsed => 2,
        };
        writer.write_all(&header)?;
        for section in [metadata_bytes, contigs.bytes, barcodes.bytes] {
            writer.write_all(&section)?;
        }

        let mut postings = Postings::new(tempfile::tempfile_in(parent)?, memory_bytes, index.rows);
        let mut posting_cursors = barcodes.offsets[..barcodes.sorted_ids.len()].to_vec();
        records.rewind()?;
        let mut reader = BufReader::new(records);
        let mut bytes = [0; ROW_SIZE];
        for position in 0..index.rows {
            reader.read_exact(&mut bytes)?;
            let mut row = Row::decode(&bytes);
            row.contig = contigs.sorted_ids[row.contig as usize];
            row.barcode = barcodes.sorted_ids[row.barcode as usize];
            writer.write_all(&row.encode())?;

            let cursor = &mut posting_cursors[row.barcode as usize];
            postings.push(*cursor, position)?;
            *cursor += 1;
        }
        drop(reader);
        for offset in barcodes.offsets {
            writer.write_all(&offset.to_le_bytes())?;
        }
        postings.finish(posting_bytes, &mut writer)?;
        let checksum = writer.crc().sum();
        let mut writer = writer.into_inner();
        writer.write_all(&checksum.to_le_bytes())?;
        writer.flush()?;
    }
    crate::resources::check_rss()?;
    temporary.as_file().sync_all()?;
    temporary
        .persist_noclobber(path)
        .map_err(|error| error.error)?;
    Ok(())
}
