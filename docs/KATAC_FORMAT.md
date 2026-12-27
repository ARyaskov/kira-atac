# KATAC fragment cache versions 1 and 2

KATAC stores one sample and sequencing library in an architecture-independent,
little-endian file. It uses zero-based half-open coordinates. Every row
represents an imported observation with its own read support. Input
deduplication, annotation provenance and source sequence verification belong
to the calling workflow.

Caches written before the status extension carry zero (unknown). Older
readers that require two zero reserved bytes reject explicit declarations.
The reader and writer check that collapsed rows have distinct contig,
start, end, barcode and strand keys. The status does not prove molecular
independence or identify PCR duplicates in the absence of supporting data.

## Header and sections

| Offset | Type | Meaning |
| ---: | --- | --- |
| 0 | 8 bytes | Magic `4b 41 54 41 43 00 0d 0a` |
| 8 | u16 | Version `1` or `2` |
| 10 | u8 | Coordinate width `8` |
| 11 | u8 | Dictionary ID width `4` |
| 12 | u8 | Coordinate state. `0` unknown, `1` raw alignment, `2` Tn5-adjusted |
| 13 | u8 | Little-endian marker `1` |
| 14 | u8 | Reserved zero byte |
| 15 | u8 | Deduplication. 0 unknown, 1 collapsed, 2 uncollapsed |
| 16 | 96 bytes | Six section descriptors, each a u64 absolute offset and a u64 byte length |

The first section starts at byte 112. Sections are contiguous in directory
order. Strings use a u32 byte length followed by that many UTF-8 bytes.

| Section | Encoding |
| --- | --- |
| Metadata | Three strings in order. Sample, library, caller-supplied reference identity |
| Contigs | Lexically sorted unique strings. Position supplies the zero-based contig ID |
| Barcodes | Lexically sorted unique strings. Position supplies the zero-based barcode ID |
| Rows | Fixed-width 48-byte fragment records ordered by contig ID, start, end, barcode ID, strand and support |
| Cell directory | One u64 posting-list offset per barcode followed by an end sentinel |
| Cell postings | Ordered u64 row IDs for each barcode |

Each row stores four u64 values at offsets 0, 8, 16 and 24 for start, end,
support and maximum end seen so far on that contig. The following two
u32 values store the contig and barcode IDs. Byte 40 encodes absent,
forward or reverse strand as 0, 1 or 2. Bytes 41 through 47 are zero.

The file ends with a little-endian u32 CRC-32 over the header and all six
sections. CRC-32 detects accidental corruption. Separate reference digests
and cryptographic authentication are outside this format version.

## Opening and querying

Use `Cache::from_bytes` to transfer ownership of immutable bytes for
complete validation without a disk snapshot. Both `query --regions` and
`query --barcodes` reuse a single validated cache. Results are concatenated
in request order, so repeated and overlapping requests can emit duplicate
rows. Empty queries contribute no rows. The library also exposes numeric
barcode positions for [cell-block processing](STREAMING.md).

`Cache::open` copies the input into a private temporary backing file and
maps that snapshot. It checks the version, checksum, section lengths,
dictionary identities, row order, intervals and both indexes before exposing
queries. This path requires additional temporary disk space equal to the
input file size. The operating system must keep the temporary backing
object private. Callers that control all possible writes and truncation
can opt into the unsafe `Cache::open_mapped` API under its immutability
contract.

Region queries binary-search the contig dictionary and the prefix maximum of
fragment ends. Candidates with starts before the query end are filtered by
the exact overlap predicate. Nested long fragments may increase the number
of candidates. Barcode queries binary-search the barcode dictionary and
iterate the corresponding posting list without copying fragment strings.

The writer materializes sort references, dictionaries and postings in memory.
It writes to a sibling temporary file, synchronizes the completed file and
renames it into place. The CLI publishes new caches and preserves an existing
path. The library also exposes atomic replacement. Version
1 uses a fixed row layout with no compression or compatibility projection
to other binary formats.

## Optional reference identity in version 2

A cache imported with genome sizes uses version 2. All version 1 sections,
offsets and CRC rules still apply. After the three metadata strings, version
2 stores one mandatory and one optional length-prefixed lowercase hexadecimal
SHA-256 string. The first hashes sorted contig records (name, NUL, little-endian
u64 length). The optional second hashes sorted records containing the name,
NUL and 32 raw SHA-256 bytes of the uppercase, unwrapped FASTA bases.
Descriptions are ignored. FASTA identifiers and lengths must exactly match
the supplied dictionary. A dictionary match alone cannot verify bases.
Without sizes the writer still emits version 1. Filtering preserves the
original reference identity. Version 1 readers reject version 2.

For matrix, qc and run, --contig-aliases accepts one source BED/TSS name
and one reference name per line separated by a tab. Only contigs are
translated. Feature IDs remain stable. Chained and many-to-one mappings
are errors. No aliases are inferred.
