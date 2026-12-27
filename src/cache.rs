//! Versioned, indexed storage for a single sample and sequencing library.

mod stream;

use crate::{
    Error, Result,
    fragment::{CoordinateState, Fragment, Strand, valid_identifier},
};
use flate2::{Crc, CrcWriter};
use memmap2::Mmap;
use std::{
    collections::{BTreeSet, HashMap},
    fs::File,
    io::{self, BufWriter, Read, Write},
    ops::Range,
    path::Path,
};
use tempfile::NamedTempFile;

const MAGIC: &[u8; 8] = b"KATAC\0\r\n";
const VERSION: u16 = 1;
const SECTION_COUNT: usize = 6;
const HEADER_SIZE: usize = 16 + 16 * SECTION_COUNT;
const ROW_SIZE: usize = 48;
const CHECKSUM_SIZE: usize = 4;

#[derive(Clone, Debug)]
pub struct CacheMetadata {
    pub sample: String,
    pub library: String,
    /// Caller-provided reference identity. This value alone does not verify reference content.
    pub reference: String,
    pub coordinate_state: CoordinateState,
}

#[derive(Clone, Copy, Debug)]
pub struct FragmentRef<'a> {
    pub contig: &'a str,
    pub start: u64,
    pub end: u64,
    pub barcode: &'a str,
    pub support: u64,
    pub strand: Option<Strand>,
}

impl<'a> From<&'a Fragment> for FragmentRef<'a> {
    fn from(fragment: &'a Fragment) -> Self {
        Self {
            contig: &fragment.contig,
            start: fragment.start,
            end: fragment.end,
            barcode: &fragment.barcode,
            support: fragment.support,
            strand: fragment.strand,
        }
    }
}

impl FragmentRef<'_> {
    pub fn to_owned(self) -> Fragment {
        Fragment {
            contig: self.contig.to_owned(),
            start: self.start,
            end: self.end,
            barcode: self.barcode.to_owned(),
            support: self.support,
            strand: self.strand,
        }
    }
}

enum CacheData {
    Mapped(Mmap),
    Owned(Box<[u8]>),
}

impl std::ops::Deref for CacheData {
    type Target = [u8];

    fn deref(&self) -> &Self::Target {
        match self {
            Self::Mapped(map) => map,
            Self::Owned(bytes) => bytes,
        }
    }
}

use crate::provenance::Deduplication;
pub struct Cache {
    deduplication: Deduplication,
    data: CacheData,
    metadata: CacheMetadata,
    reference_identity: Option<crate::reference::Identity>,
    contigs: Vec<String>,
    barcodes: Vec<String>,
    contig_ranges: Vec<Range<usize>>,
    rows: Range<usize>,
    cell_directory: Range<usize>,
    cell_postings: Range<usize>,
}

impl Cache {
    /// Open an untrusted cache through a private disk snapshot.
    ///
    /// The original path can be replaced or truncated while this cache is open.
    /// Opening requires temporary disk space equal to the input length.
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let source = File::open(path)?;
        let size = checked_file_size(&source)?;
        crate::resources::charge(size)?;
        let mut snapshot = tempfile::tempfile()?;
        if io::copy(&mut source.take(size), &mut snapshot)? != size {
            return Err(invalid("source was truncated during cache snapshot"));
        }
        // SAFETY: The temporary file was created privately, has never been published,
        // and receives no further writes. The map retains the backing object itself.
        let data = unsafe { Mmap::map(&snapshot)? };
        Self::decode(CacheData::Mapped(data))
    }

    /// Open owned immutable cache data without a temporary disk snapshot.
    ///
    /// Use this for bytes downloaded or already held in memory. The bytes
    /// undergo the same complete validation as a cache opened from disk.
    /// The memory is released when the cache is dropped.
    pub fn from_bytes(bytes: impl Into<Box<[u8]>>) -> Result<Self> {
        Self::decode(CacheData::Owned(bytes.into()))
    }

    /// Open a cache directly without a temporary copy.
    ///
    /// # Safety
    ///
    /// The backing file must remain unchanged and untruncated by every process
    /// for the lifetime of the returned cache, including while opening it.
    pub unsafe fn open_mapped(path: impl AsRef<Path>) -> Result<Self> {
        let file = File::open(path)?;
        checked_file_size(&file)?;
        // SAFETY: The caller guarantees that no writes or truncation can occur.
        let data = unsafe { Mmap::map(&file)? };
        Self::decode(CacheData::Mapped(data))
    }

    /// Write a deterministic cache and atomically publish it at the output path.
    pub fn write(
        path: impl AsRef<Path>,
        metadata: &CacheMetadata,
        fragments: &[Fragment],
    ) -> Result<()> {
        Self::write_impl(path.as_ref(), metadata, fragments, true, None)
    }

    /// Atomically publish a new cache and preserve an existing path.
    pub fn write_new(
        path: impl AsRef<Path>,
        metadata: &CacheMetadata,
        fragments: &[Fragment],
    ) -> Result<()> {
        Self::write_impl(path.as_ref(), metadata, fragments, false, None)
    }

    pub fn write_identified(
        path: impl AsRef<Path>,
        metadata: &CacheMetadata,
        fragments: &[Fragment],
        identity: Option<&crate::reference::Identity>,
    ) -> Result<()> {
        Self::write_impl(path.as_ref(), metadata, fragments, false, identity)
    }

    /// Publish a cache from a bounded stream without replacing an existing file.
    ///
    /// The sort budget bounds run and posting buffers. Distinct contig and
    /// barcode dictionaries remain in memory. If sorted, the input must be
    /// ordered by contig, start, end, barcode, strand and support.
    pub fn write_stream(
        path: impl AsRef<Path>,
        metadata: &CacheMetadata,
        fragments: impl IntoIterator<Item = Result<Fragment>>,
        identity: Option<&crate::reference::Identity>,
        memory_bytes: usize,
        sorted: bool,
    ) -> Result<()> {
        Self::write_declared(
            path,
            metadata,
            fragments,
            identity,
            memory_bytes,
            sorted,
            Deduplication::Unknown,
        )
    }

    pub(crate) fn fragment_digest(&self) -> String {
        use sha2::{Digest, Sha256};
        let mut hash = Sha256::new();
        hash.update(b"katac-observations-v1");
        for labels in [&self.contigs, &self.barcodes] {
            hash.update((labels.len() as u64).to_le_bytes());
            for label in labels {
                hash.update((label.len() as u64).to_le_bytes());
                hash.update(label.as_bytes());
            }
        }
        hash.update(&self.data[self.rows.clone()]);
        crate::reference::finish(hash)
    }
    pub fn deduplication(&self) -> Deduplication {
        self.deduplication
    }

    /// Verify a new collapsed declaration against the sorted row keys.
    pub fn resolved_deduplication(&self, requested: Deduplication) -> Result<Deduplication> {
        let resolved = self.deduplication.resolve(requested)?;
        if resolved == Deduplication::Collapsed && self.deduplication == Deduplication::Unknown {
            let mut last = None;
            for f in self.fragments() {
                let key = (f.contig, f.start, f.end, f.barcode, f.strand);
                if last.replace(key) == Some(key) {
                    return Err(invalid("repeated fragment in declared collapsed library"));
                }
            }
        }
        Ok(resolved)
    }

    pub fn write_declared(
        path: impl AsRef<Path>,
        metadata: &CacheMetadata,
        fragments: impl IntoIterator<Item = Result<Fragment>>,
        identity: Option<&crate::reference::Identity>,
        memory_bytes: usize,
        sorted: bool,
        deduplication: Deduplication,
    ) -> Result<()> {
        stream::write(
            path.as_ref(),
            metadata,
            fragments,
            identity,
            memory_bytes,
            sorted,
            deduplication,
        )
    }

    /// The barcode dictionary in numeric ID order.
    pub fn barcode_names(&self) -> &[String] {
        &self.barcodes
    }

    /// Fragments for one numeric barcode ID, in coordinate order.
    ///
    /// Unknown IDs yield an empty iterator.
    pub fn by_cell_id(
        &self,
        id: usize,
    ) -> impl ExactSizeIterator<Item = FragmentRef<'_>> + use<'_> {
        let positions = if id < self.barcodes.len() {
            self.postings_for(id)
        } else {
            0..0
        };
        positions.map(|posting| self.fragment(self.posting(posting)))
    }

    pub fn identity(&self) -> Option<&crate::reference::Identity> {
        self.reference_identity.as_ref()
    }

    pub fn contig_counts(&self) -> impl Iterator<Item = (&str, usize)> {
        self.contigs
            .iter()
            .zip(&self.contig_ranges)
            .map(|(name, range)| (name.as_str(), range.len()))
    }

    fn write_impl(
        path: &Path,
        metadata: &CacheMetadata,
        fragments: &[Fragment],
        replace: bool,
        identity: Option<&crate::reference::Identity>,
    ) -> Result<()> {
        let parent = path.parent().filter(|p| !p.as_os_str().is_empty());
        let mut temporary = NamedTempFile::new_in(parent.unwrap_or(Path::new(".")))?;
        {
            let mut writer = BufWriter::new(temporary.as_file_mut());
            encode(&mut writer, metadata, fragments, identity)?;
            writer.flush()?;
        }
        temporary.as_file().sync_all()?;
        if replace {
            temporary.persist(path)
        } else {
            temporary.persist_noclobber(path)
        }
        .map_err(|error| error.error)?;
        Ok(())
    }

    pub fn metadata(&self) -> &CacheMetadata {
        &self.metadata
    }

    pub fn len(&self) -> usize {
        self.rows.len() / ROW_SIZE
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn fragments(&self) -> impl ExactSizeIterator<Item = FragmentRef<'_>> {
        (0..self.len()).map(|id| self.fragment(id))
    }

    /// Return all fragment bodies overlapping the nonempty half-open query.
    pub fn query(
        &self,
        contig: &str,
        start: u64,
        end: u64,
    ) -> Result<impl Iterator<Item = FragmentRef<'_>> + use<'_>> {
        if start >= end {
            return Err(invalid("query start must be less than query end"));
        }
        let mut candidates = 0..0;
        if let Ok(id) = self
            .contigs
            .binary_search_by(|name| name.as_str().cmp(contig))
        {
            let range = self.contig_ranges[id].clone();
            let first = lower_bound(range.clone(), |row| self.row(row).maximum_end <= start);
            let last = lower_bound(first..range.end, |row| self.row(row).start < end);
            candidates = first..last;
        }
        Ok(candidates.filter_map(move |row| {
            let fragment = self.fragment(row);
            (fragment.end > start).then_some(fragment)
        }))
    }

    /// Return all fragments of a barcode in coordinate order.
    pub fn for_barcode(
        &self,
        barcode: &str,
    ) -> impl ExactSizeIterator<Item = FragmentRef<'_>> + use<'_> {
        let id = self
            .barcodes
            .binary_search_by(|name| name.as_str().cmp(barcode))
            .unwrap_or(self.barcodes.len());
        self.by_cell_id(id)
    }

    fn postings_for(&self, barcode: usize) -> Range<usize> {
        let start = self.cell_directory.start + 8 * barcode;
        le_u64(&self.data, start) as usize..le_u64(&self.data, start + 8) as usize
    }

    fn posting(&self, index: usize) -> usize {
        le_u64(&self.data, self.cell_postings.start + 8 * index) as usize
    }

    fn row(&self, id: usize) -> Row {
        let start = self.rows.start + ROW_SIZE * id;
        Row::decode(&self.data[start..start + ROW_SIZE])
    }

    fn fragment(&self, id: usize) -> FragmentRef<'_> {
        let row = self.row(id);
        FragmentRef {
            contig: &self.contigs[row.contig as usize],
            start: row.start,
            end: row.end,
            barcode: &self.barcodes[row.barcode as usize],
            support: row.support,
            strand: match row.strand {
                1 => Some(Strand::Forward),
                2 => Some(Strand::Reverse),
                _ => None,
            },
        }
    }

    fn decode(data: CacheData) -> Result<Self> {
        let (state, sections) = decode_header(&data)?;
        let [
            metadata,
            contigs,
            barcodes,
            rows,
            cell_directory,
            cell_postings,
        ] = sections;
        let mut fields = &data[metadata];
        let metadata = CacheMetadata {
            sample: decode_label(&mut fields)?,
            library: decode_label(&mut fields)?,
            reference: decode_label(&mut fields)?,
            coordinate_state: state,
        };
        let reference_identity = if data[8..10] == 2_u16.to_le_bytes() {
            let sizes = decode_label(&mut fields)?;
            let sequence = if fields.is_empty() {
                None
            } else {
                Some(decode_label(&mut fields)?)
            };
            Some(crate::reference::Identity::decode(sizes, sequence)?)
        } else {
            None
        };
        if !fields.is_empty() {
            return Err(invalid("unexpected cache metadata bytes"));
        }
        let contigs = decode_dictionary(&data[contigs])?;
        let barcodes = decode_dictionary(&data[barcodes])?;
        if contigs.iter().any(|name| name.starts_with('#')) {
            return Err(invalid("invalid contig identifier"));
        }
        let count = rows.len() / ROW_SIZE;
        if rows.len() % ROW_SIZE != 0
            || cell_directory.len() != checked_size(barcodes.len() + 1, 8)?
            || cell_postings.len() != checked_size(count, 8)?
        {
            return Err(invalid("inconsistent row or posting section sizes"));
        }

        let deduplication = match data[15] {
            0 => Deduplication::Unknown,
            1 => Deduplication::Collapsed,
            2 => Deduplication::Uncollapsed,
            _ => return Err(invalid("unsupported deduplication state")),
        };
        let mut cache = Self {
            deduplication,
            data,
            metadata,
            reference_identity,
            contigs,
            barcodes,
            contig_ranges: Vec::new(),
            rows,
            cell_directory,
            cell_postings,
        };
        cache.validate_rows()?;
        cache.validate_postings()?;
        Ok(cache)
    }

    fn validate_rows(&mut self) -> Result<()> {
        let mut previous: Option<Row> = None;
        let mut contig_ranges = vec![0..0; self.contigs.len()];
        for id in 0..self.len() {
            crate::resources::checkpoint(id)?;
            let row = self.row(id);
            if row.start >= row.end
                || row.support == 0
                || row.contig as usize >= self.contigs.len()
                || row.barcode as usize >= self.barcodes.len()
                || row.strand > 2
                || row.reserved != [0; 7]
            {
                return Err(invalid("invalid fragment row"));
            }

            if previous.is_some_and(|prior| prior.key() > row.key()) {
                return Err(invalid("fragment rows are out of coordinate order"));
            }
            if self.deduplication == Deduplication::Collapsed
                && previous.is_some_and(|p| {
                    (p.contig, p.start, p.end, p.barcode, p.strand)
                        == (row.contig, row.start, row.end, row.barcode, row.strand)
                })
            {
                return Err(invalid("duplicate row in collapsed cache"));
            }
            let range = &mut contig_ranges[row.contig as usize];
            let expected_end = match previous {
                Some(prior) if prior.contig == row.contig => prior.maximum_end.max(row.end),
                _ => {
                    range.start = id;
                    row.end
                }
            };
            range.end = id + 1;
            if row.maximum_end != expected_end {
                return Err(invalid("incorrect coordinate index maximum end"));
            }
            previous = Some(row);
        }
        if contig_ranges.iter().any(Range::is_empty) {
            return Err(invalid("contig dictionary contains an unused contig"));
        }
        self.contig_ranges = contig_ranges;
        Ok(())
    }

    fn validate_postings(&self) -> Result<()> {
        let mut previous_end = 0;
        for barcode in 0..self.barcodes.len() {
            let range = self.postings_for(barcode);
            if range.start != previous_end || range.start >= range.end || range.end > self.len() {
                return Err(invalid("invalid barcode directory range"));
            }
            previous_end = range.end;
            let mut previous_row = None;
            for index in range {
                let row = self.posting(index);
                if row >= self.len()
                    || previous_row.is_some_and(|prior| prior >= row)
                    || self.row(row).barcode as usize != barcode
                {
                    return Err(invalid("invalid barcode posting"));
                }
                previous_row = Some(row);
            }
        }
        if previous_end != self.len()
            || le_u64(&self.data, self.cell_directory.end - 8) != self.len() as u64
        {
            return Err(invalid("barcode postings do not cover the rows"));
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
struct Row {
    start: u64,
    end: u64,
    support: u64,
    maximum_end: u64,
    contig: u32,
    barcode: u32,
    strand: u8,
    reserved: [u8; 7],
}

impl Row {
    fn key(self) -> (u32, u64, u64, u32, u8, u64) {
        (
            self.contig,
            self.start,
            self.end,
            self.barcode,
            self.strand,
            self.support,
        )
    }

    fn decode(bytes: &[u8]) -> Self {
        Self {
            start: le_u64(bytes, 0),
            end: le_u64(bytes, 8),
            support: le_u64(bytes, 16),
            maximum_end: le_u64(bytes, 24),
            contig: u32::from_le_bytes(bytes[32..36].try_into().expect("fixed row length")),
            barcode: u32::from_le_bytes(bytes[36..40].try_into().expect("fixed row length")),
            strand: bytes[40],
            reserved: bytes[41..48].try_into().expect("fixed row length"),
        }
    }

    fn encode(self) -> [u8; ROW_SIZE] {
        let mut bytes = [0; ROW_SIZE];
        bytes[0..8].copy_from_slice(&self.start.to_le_bytes());
        bytes[8..16].copy_from_slice(&self.end.to_le_bytes());
        bytes[16..24].copy_from_slice(&self.support.to_le_bytes());
        bytes[24..32].copy_from_slice(&self.maximum_end.to_le_bytes());
        bytes[32..36].copy_from_slice(&self.contig.to_le_bytes());
        bytes[36..40].copy_from_slice(&self.barcode.to_le_bytes());
        bytes[40] = self.strand;
        bytes[41..48].copy_from_slice(&self.reserved);
        bytes
    }
}

fn encode(
    writer: &mut impl Write,
    metadata: &CacheMetadata,
    fragments: &[Fragment],
    identity: Option<&crate::reference::Identity>,
) -> Result<()> {
    let metadata_bytes = encode_metadata(metadata, identity)?;
    let mut contigs = BTreeSet::new();
    let mut barcodes = BTreeSet::new();
    let mut sorted = Vec::with_capacity(fragments.len());
    for fragment in fragments {
        fragment.validate()?;
        contigs.insert(fragment.contig.as_str());
        barcodes.insert(fragment.barcode.as_str());
        sorted.push(fragment);
    }
    sorted.sort_unstable_by_key(|f| {
        (
            f.contig.as_str(),
            f.start,
            f.end,
            f.barcode.as_str(),
            strand_code(f.strand),
            f.support,
        )
    });
    let (contig_bytes, contig_ids) = encode_dictionary(contigs)?;
    let (barcode_bytes, barcode_ids) = encode_dictionary(barcodes)?;
    let mut offsets = vec![0_u64; barcode_ids.len() + 1];
    for fragment in &sorted {
        offsets[barcode_ids[fragment.barcode.as_str()] as usize + 1] += 1;
    }
    for id in 1..offsets.len() {
        offsets[id] += offsets[id - 1];
    }

    let lengths = [
        metadata_bytes.len(),
        contig_bytes.len(),
        barcode_bytes.len(),
        checked_size(fragments.len(), ROW_SIZE)?,
        checked_size(offsets.len(), 8)?,
        checked_size(fragments.len(), 8)?,
    ];
    let mut writer = CrcWriter::new(writer);
    writer.write_all(&versioned_header(
        metadata.coordinate_state,
        lengths,
        identity.is_some(),
    )?)?;
    for section in [&metadata_bytes, &contig_bytes, &barcode_bytes] {
        writer.write_all(section)?;
    }

    let mut posting_cursor = offsets[..barcode_ids.len()].to_vec();
    let mut postings = vec![0_u64; sorted.len()];
    let mut previous_contig = None;
    let mut maximum_end = 0;
    for (position, fragment) in sorted.into_iter().enumerate() {
        let contig = contig_ids[fragment.contig.as_str()];
        let barcode = barcode_ids[fragment.barcode.as_str()];
        if previous_contig != Some(contig) {
            maximum_end = 0;
        }
        maximum_end = maximum_end.max(fragment.end);
        previous_contig = Some(contig);

        writer.write_all(
            &Row {
                start: fragment.start,
                end: fragment.end,
                support: fragment.support,
                maximum_end,
                contig,
                barcode,
                strand: strand_code(fragment.strand),
                reserved: [0; 7],
            }
            .encode(),
        )?;

        let cursor = &mut posting_cursor[barcode as usize];
        postings[*cursor as usize] = position as u64;
        *cursor += 1;
    }
    for position in offsets.into_iter().chain(postings) {
        writer.write_all(&position.to_le_bytes())?;
    }
    let checksum = writer.crc().sum();
    writer.into_inner().write_all(&checksum.to_le_bytes())?;
    Ok(())
}

fn encode_metadata(
    metadata: &CacheMetadata,
    identity: Option<&crate::reference::Identity>,
) -> Result<Vec<u8>> {
    let mut metadata_bytes = Vec::new();
    for label in [&metadata.sample, &metadata.library, &metadata.reference] {
        encode_label(&mut metadata_bytes, label)?;
    }
    if let Some(identity) = identity {
        encode_label(&mut metadata_bytes, identity.sizes())?;
        if let Some(sequence) = identity.sequence() {
            encode_label(&mut metadata_bytes, sequence)?;
        }
    }
    Ok(metadata_bytes)
}

fn versioned_header(
    coordinates: CoordinateState,
    lengths: [usize; SECTION_COUNT],
    identified: bool,
) -> Result<[u8; HEADER_SIZE]> {
    let mut header = encode_header(coordinates, lengths)?;
    if identified {
        header[8..10].copy_from_slice(&2_u16.to_le_bytes());
    }
    Ok(header)
}

fn encode_header(
    state: CoordinateState,
    lengths: [usize; SECTION_COUNT],
) -> Result<[u8; HEADER_SIZE]> {
    let mut bytes = [0; HEADER_SIZE];
    bytes[0..8].copy_from_slice(MAGIC);
    bytes[8..10].copy_from_slice(&VERSION.to_le_bytes());
    bytes[10] = 8; // Coordinate width.
    bytes[11] = 4; // Dictionary ID width.
    bytes[12] = match state {
        CoordinateState::Unknown => 0,
        CoordinateState::RawAlignment => 1,
        CoordinateState::Tn5Adjusted => 2,
    };
    bytes[13] = 1; // Little endian.
    // Compression and deduplication status default to uncompressed and unknown.
    let mut offset = HEADER_SIZE;
    for (section, length) in lengths.into_iter().enumerate() {
        let directory = 16 + 16 * section;
        bytes[directory..directory + 8].copy_from_slice(&(offset as u64).to_le_bytes());
        bytes[directory + 8..directory + 16].copy_from_slice(&(length as u64).to_le_bytes());
        offset = offset
            .checked_add(length)
            .ok_or_else(|| invalid("cache length overflow"))?;
    }
    Ok(bytes)
}

fn decode_header(data: &[u8]) -> Result<(CoordinateState, [Range<usize>; SECTION_COUNT])> {
    if data.len() < HEADER_SIZE + CHECKSUM_SIZE || &data[..8] != MAGIC {
        return Err(invalid("invalid KATAC header or magic"));
    }
    if data[8..10] != VERSION.to_le_bytes() && data[8..10] != 2_u16.to_le_bytes() {
        return Err(invalid("unsupported KATAC format version"));
    }
    if data[10..12] != [8, 4] || data[13..15] != [1, 0] {
        return Err(invalid("unsupported KATAC width, byte order or encoding"));
    }
    let state = match data[12] {
        0 => CoordinateState::Unknown,
        1 => CoordinateState::RawAlignment,
        2 => CoordinateState::Tn5Adjusted,
        _ => return Err(invalid("unknown fragment coordinate state")),
    };

    let payload_end = data.len() - CHECKSUM_SIZE;
    let mut offset = HEADER_SIZE;
    let mut sections = std::array::from_fn(|_| 0..0);
    for (index, section) in sections.iter_mut().enumerate() {
        let directory = 16 + 16 * index;
        let start = usize::try_from(le_u64(data, directory))
            .map_err(|_| invalid("section offset exceeds the supported address space"))?;
        let len = usize::try_from(le_u64(data, directory + 8))
            .map_err(|_| invalid("section length exceeds the supported address space"))?;
        let end = start
            .checked_add(len)
            .ok_or_else(|| invalid("section length overflow"))?;
        if start != offset || end > payload_end {
            return Err(invalid(
                "cache section overlaps or extends beyond its payload",
            ));
        }
        *section = start..end;
        offset = end;
    }
    if offset != payload_end {
        return Err(invalid("unrecognized payload after the section directory"));
    }
    let mut digest = Crc::new();
    digest.update(&data[..payload_end]);
    if digest.sum().to_le_bytes() != data[payload_end..] {
        return Err(invalid("cache checksum mismatch"));
    }
    Ok((state, sections))
}

fn encode_dictionary(labels: BTreeSet<&str>) -> Result<(Vec<u8>, HashMap<&str, u32>)> {
    let mut bytes = Vec::new();
    let mut ids = HashMap::with_capacity(labels.len());
    for (id, label) in labels.into_iter().enumerate() {
        let id = u32::try_from(id).map_err(|_| invalid("dictionary exceeds 32-bit ID capacity"))?;
        encode_label(&mut bytes, label)?;
        ids.insert(label, id);
    }
    Ok((bytes, ids))
}

fn decode_dictionary(mut bytes: &[u8]) -> Result<Vec<String>> {
    let mut labels = Vec::new();
    while !bytes.is_empty() {
        let label = decode_label(&mut bytes)?;
        if !valid_identifier(&label) {
            return Err(invalid("invalid cache dictionary identifier"));
        }
        if labels.last().is_some_and(|previous| previous >= &label) {
            return Err(invalid("dictionary labels are duplicated or out of order"));
        }
        labels.push(label);
    }
    Ok(labels)
}

fn encode_label(bytes: &mut Vec<u8>, label: &str) -> Result<()> {
    if !valid_label(label) {
        return Err(invalid(
            "cache labels must be nonempty and contain no control characters",
        ));
    }
    let length = u32::try_from(label.len()).map_err(|_| invalid("cache label is too long"))?;
    bytes.extend(length.to_le_bytes());
    bytes.extend(label.as_bytes());
    Ok(())
}

fn decode_label(bytes: &mut &[u8]) -> Result<String> {
    let Some((size, tail)) = bytes.split_first_chunk::<4>() else {
        return Err(invalid("truncated cache label length"));
    };
    let size = u32::from_le_bytes(*size) as usize;
    let (label, rest) = tail
        .split_at_checked(size)
        .ok_or_else(|| invalid("truncated cache label"))?;
    let label = std::str::from_utf8(label).map_err(|_| invalid("cache label is not UTF-8"))?;
    if !valid_label(label) {
        return Err(invalid(
            "cache labels must be nonempty and contain no control characters",
        ));
    }
    *bytes = rest;
    Ok(label.to_owned())
}

fn valid_label(label: &str) -> bool {
    !label.is_empty() && !label.chars().any(char::is_control)
}

fn strand_code(strand: Option<Strand>) -> u8 {
    match strand {
        None => 0,
        Some(Strand::Forward) => 1,
        Some(Strand::Reverse) => 2,
    }
}

fn lower_bound(mut range: Range<usize>, predicate: impl Fn(usize) -> bool) -> usize {
    while range.start < range.end {
        let center = range.start + (range.end - range.start) / 2;
        if predicate(center) {
            range.start = center + 1;
        } else {
            range.end = center;
        }
    }
    range.start
}

fn le_u64(bytes: &[u8], start: usize) -> u64 {
    u64::from_le_bytes(
        bytes[start..start + 8]
            .try_into()
            .expect("validated byte range"),
    )
}

fn checked_size(count: usize, width: usize) -> Result<usize> {
    count
        .checked_mul(width)
        .ok_or_else(|| invalid("cache section size overflow"))
}

fn checked_file_size(source: &File) -> Result<u64> {
    let metadata = source.metadata()?;
    let size = metadata.len();
    if !metadata.is_file() || size < (HEADER_SIZE + CHECKSUM_SIZE) as u64 {
        return Err(invalid(
            "cache must be a regular file with a complete header",
        ));
    }
    Ok(size)
}

fn invalid(message: &str) -> Error {
    Error::Invalid(message.to_owned())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    fn metadata() -> CacheMetadata {
        CacheMetadata {
            sample: "sample-a".into(),
            library: "library-a".into(),
            reference: "reference-v1".into(),
            coordinate_state: CoordinateState::Tn5Adjusted,
        }
    }

    fn fragment(contig: &str, start: u64, end: u64, barcode: &str, support: u64) -> Fragment {
        Fragment {
            contig: contig.into(),
            start,
            end,
            barcode: barcode.into(),
            support,
            strand: Some(Strand::Reverse),
        }
    }

    #[test]
    fn reopened_cache_uses_half_open_overlap_and_barcode_postings() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let path = directory.path().join("fragments.katac");
        let chromosome_a = fragment("chr1", 2, 125, "AAA", 3);
        let chromosome_b = fragment("chr2", 4, 40, "AAA", 1);
        let nested = fragment("chr1", 8, 10, "CCC", 7);
        let touches_right = fragment("chr1", 18, 23, "AAA", 2);
        Cache::write(
            &path,
            &metadata(),
            &[
                chromosome_b.clone(),
                touches_right.clone(),
                nested.clone(),
                chromosome_a.clone(),
            ],
        )?;
        let cache = Cache::open(&path)?;
        assert_eq!(cache.metadata().sample, "sample-a");
        assert_eq!(cache.metadata().library, "library-a");
        assert_eq!(cache.metadata().reference, "reference-v1");
        assert_eq!(
            cache.metadata().coordinate_state,
            CoordinateState::Tn5Adjusted
        );
        assert_eq!(
            cache
                .fragments()
                .map(FragmentRef::to_owned)
                .collect::<Vec<_>>(),
            [
                chromosome_a.clone(),
                nested,
                touches_right.clone(),
                chromosome_b.clone()
            ]
        );
        assert_eq!(
            cache
                .query("chr1", 10, 18)?
                .map(FragmentRef::to_owned)
                .collect::<Vec<_>>(),
            std::slice::from_ref(&chromosome_a)
        );
        assert_eq!(
            cache
                .for_barcode("AAA")
                .map(FragmentRef::to_owned)
                .collect::<Vec<_>>(),
            [chromosome_a, touches_right, chromosome_b]
        );
        assert_eq!(cache.query("chr3", 0, 125)?.count(), 0);
        assert_eq!(cache.for_barcode("GGG").len(), 0);
        assert!(cache.query("chr1", 3, 3).is_err());
        Ok(())
    }

    #[test]
    fn overlap_index_matches_a_direct_filter() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let path = directory.path().join("fragments.katac");
        let mut rows = Vec::new();
        for index in (0..42).rev() {
            rows.push(fragment(
                if index % 2 == 0 { "chr1" } else { "chr2" },
                index,
                index + (index * 7 % 23) + 1,
                if index % 3 == 0 { "AAA" } else { "CCC" },
                index + 1,
            ));
        }
        Cache::write(&path, &metadata(), &rows)?;
        let cache = Cache::open(&path)?;
        for chr in ["chr1", "chr2", "chr3"] {
            for start in 0..70 {
                for end in start + 1..=70 {
                    let mut expected = rows
                        .iter()
                        .filter(|row| row.contig == chr && row.start < end && row.end > start)
                        .map(|row| row.support)
                        .collect::<Vec<_>>();
                    expected.sort_unstable();
                    let observed = cache
                        .query(chr, start, end)?
                        .map(|row| row.support)
                        .collect::<Vec<_>>();
                    assert_eq!(observed, expected, "{chr}:{start}-{end}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn snapshot_is_independent_from_source_and_failed_write_preserves_target() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let path = directory.path().join("fragments.katac");
        let valid = fragment("chr1", 0, 1, "AAA", 2);
        Cache::write(&path, &metadata(), std::slice::from_ref(&valid))?;
        let cache = Cache::open(&path)?;
        let invalid = fragment("chr1", 1, 1, "AAA", 2);
        assert!(Cache::write(&path, &metadata(), &[invalid]).is_err());
        assert_eq!(Cache::open(&path)?.len(), 1);

        fs::write(&path, [])?;
        assert!(Cache::open(&path).is_err());
        assert_eq!(
            cache.fragments().next().map(FragmentRef::to_owned),
            Some(valid)
        );

        Cache::write(&path, &metadata(), &[])?;
        // SAFETY: This test owns the directory and leaves the file untouched until
        // after the mapping is dropped.
        let mapped = unsafe { Cache::open_mapped(&path)? };
        assert!(mapped.is_empty());
        assert_eq!(mapped.for_barcode("AAA").len(), 0);
        Ok(())
    }

    #[test]
    fn version_one_matches_independent_binary_fixture() -> Result<()> {
        // This fixture was encoded independently with Python struct and zlib.crc32.
        let golden = [
            0x4b, 0x41, 0x54, 0x41, 0x43, 0x00, 0x0d, 0x0a, 0x01, 0x00, 0x08, 0x04, 0x02, 0x01,
            0x00, 0x00, 0x70, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x0f, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x7f, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x05, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x84, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x05, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x89, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x30, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xb9, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x10, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xc9, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x01, 0x00, 0x00, 0x00, 0x73, 0x01, 0x00, 0x00, 0x00, 0x6c, 0x01, 0x00, 0x00, 0x00,
            0x72, 0x01, 0x00, 0x00, 0x00, 0x63, 0x01, 0x00, 0x00, 0x00, 0x41, 0x10, 0x00, 0x00,
            0x00, 0x01, 0x00, 0x00, 0x00, 0x19, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00, 0x19, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x02, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xaa,
            0x1a, 0x8a, 0xca,
        ];
        let directory = tempfile::tempdir()?;
        let path = directory.path().join("fragments.katac");
        fs::write(&path, golden)?;
        let cache = Cache::open(&path)?;
        let expected = fragment("c", 4_294_967_312, 4_294_967_321, "A", 4_294_967_296);
        assert_eq!(
            cache.fragments().next().map(FragmentRef::to_owned),
            Some(expected.clone())
        );

        Cache::write(&path, cache.metadata(), &[expected])?;
        assert_eq!(fs::read(&path)?, golden);
        Ok(())
    }

    #[test]
    fn collapsed_cache_rejects_repeat_keys_even_with_a_valid_checksum() -> Result<()> {
        let tmp = tempfile::tempdir()?;
        let path = tmp.path().join("repeated");
        Cache::write(
            &path,
            &metadata(),
            &[
                fragment("chr1", 0, 1, "AAA", 1),
                fragment("chr1", 0, 1, "AAA", 3),
            ],
        )?;
        let mut bytes = fs::read(path)?;
        bytes[15] = 1;
        let len = bytes.len() - CHECKSUM_SIZE;
        let mut digest = Crc::new();
        digest.update(&bytes[..len]);
        bytes[len..].copy_from_slice(&digest.sum().to_le_bytes());
        assert!(Cache::from_bytes(bytes).is_err());
        Ok(())
    }

    #[test]
    fn corrupt_caches_are_rejected_even_with_a_valid_checksum() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let path = directory.path().join("fragments.katac");
        Cache::write(&path, &metadata(), &[fragment("chr1", 0, 1, "AAA", 2)])?;
        let original = fs::read(&path)?;
        let (_, sections) = decode_header(&original)?;
        let changes = [
            ("version", 8, 2_u8),
            ("section offset", 16, 1),
            ("coordinate prefix maximum", sections[3].start + 24, 2),
            ("cell directory", sections[4].start + 8, 2),
            ("cell posting", sections[5].start, 1),
        ];
        for (description, offset, replacement) in changes {
            let mut bytes = original.clone();
            bytes[offset] = replacement;
            let payload_end = bytes.len() - CHECKSUM_SIZE;
            let mut digest = Crc::new();
            digest.update(&bytes[..payload_end]);
            bytes[payload_end..].copy_from_slice(&digest.sum().to_le_bytes());
            fs::write(&path, bytes)?;
            assert!(
                Cache::open(&path).is_err(),
                "accepted corrupt {description}"
            );
        }
        let mut bytes = original;
        let last = bytes.last_mut().expect("checksum trailer");
        *last ^= 1;
        fs::write(&path, &bytes)?;
        assert!(Cache::open(&path).is_err());
        for truncate_at in [0, 113, bytes.len() - 1] {
            fs::write(&path, &bytes[..truncate_at])?;
            assert!(Cache::open(&path).is_err());
        }
        Ok(())
    }
}
