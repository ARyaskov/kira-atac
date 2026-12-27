# Engineering report for the original baseline

This report describes the implementation and benchmarks through commit
`c737f45`. For the subsequent changes, see [current compatibility](COMPATIBILITY.md),
[reference identity](KATAC_FORMAT.md), [cell calling](CELL_CALLING.md),
[peak validation](PEAK_VALIDATION.md), [numerical methods](STATISTICS.md)
and [replicate-aware analysis](DIFFERENTIAL.md). Historical timings and
resource measurements below apply to the earlier implementation.

## Implementation and data flow

The Rust 1.100.1 library and CLI implement a fragment-first accessibility
workflow. The `run` command imports one library, opens one validated cache,
computes QC and explicit filter decisions, and uses the retained cell IDs
to build a peak matrix. It can also write TF-IDF and LSI outputs. The
full command and format matrix is in [Compatibility](COMPATIBILITY.md).
The public library exposes the parser, paired alignment conversion,
barcode correction, sort, cache, QC, matrix, annotation and numerical
analysis modules for direct use.

- **Assays and formats.** Paired bulk ATAC can use a bulk barcode. scATAC,
  snATAC and multiome accessibility can use tagged paired SAM/BAM or supplied
  fragments. TSV/gzip, KATAC, BED, genome sizes, Matrix Market, KIRA Peaks
  MEX, bedGraph and metadata TSV are implemented. CRAM decoding is delegated
  to KIRA BAM and has no integration fixture here.
- **Coordinates and Tn5.** Native intervals are zero-based and half-open.
  The SAM/BAM fixture checks a reverse CIGAR reference span with clipping,
  the original pair span and exact adjusted bounds. `+4/-5` is applied to
  the aligned half-open span when requested. Insertions use the first and
  last represented adjusted bases. Label-based reference identity and
  optional sizes validation require the caller to verify assembly content.
- **Cell identity and duplicates.** Pair conversion validates mate identity,
  mapping eligibility and barcode agreement. It collapses exact spans
  within one library and retains read support. Fragment TSV sorting and
  deduplication also use strand. Barcode correction uses exact whitelist
  membership followed by unique Hamming-distance-one lookup and rejects
  unresolved ties by default. The matrix merge matches feature IDs and
  intervals, namespaces cell barcodes by sample and writes a provenance TSV.
- **Persistent storage.** KATAC v1 uses dictionaries, fixed-width
  little-endian rows, per-contig prefix ends, barcode postings and CRC-32.
  The cache validates all sections and has an independent byte-level
  fixture. A safe open copies to a private mapped snapshot. See the
  [binary format and safety contract](KATAC_FORMAT.md).
- **QC and counts.** Per-cell output covers fragment rows, read support,
  nucleosome size classes, FRiP by three denominators, optional mitochondrial
  and blacklist fractions, and strand-aware TSS enrichment. Library totals
  and a simple HTML report accompany the TSVs. Peak and custom counting use
  interval lookup, tiles use direct arithmetic, and counts use checked u64
  values. The five strategies include body, insertion, paired insertion,
  overlapping bases and binary. The canonical CSC representation keeps
  features as rows and supports cells with empty columns.
- **Gene and regulatory output.** BED6 gene activity supports body, upstream
  promoter, or both, with clipping and exact named output. Peak annotation
  adds body/promoter overlap and nearest TSS with signed distance and ties.
  BedGraph uses sparse boundary sweeps. Native peak calls use fixed bins,
  uniform background and corrected conservative tail bounds. Consensus
  uses distinct-sample overlap support.
- **Numerical analysis.** Raw integer counts and normalized real counts
  have distinct outputs. Signac-source TF-IDF and native TF-IDF have
  independent formula tests. The seeded sparse LSI solver reports
  embeddings, feature loadings, singular values and residual diagnostics.
  Pseudobulk preserves exact count sums by sample and stratum. The
  two-condition differential method uses independent samples, conditional
  on exchangeability, and validated exact or seeded permutations with BH.
  Motif enrichment tests supplied presence in an explicit peak universe.
  See [method definitions and limits](STATISTICS.md).

## Compatibility and KIRA reuse

The Signac 1.17.1 TF-IDF formulas were checked against pinned source.
Cell Ranger ATAC 2.2 provides the five-column and coordinate-adjustment
format contract. Native QC, gene activity and peak calls use KIRA method
definitions. SnapATAC2 2.10.0 matched every entry in an insertion MEX comparison on a
public 10x fragment subset. ArchR, broader Cell Ranger output validation,
Signac runtime comparison and tool-object interoperability remain open. The project links KIRA BAM and uses KIRA SIMD
for AVX2 scanning. Potential interval, reference, and sparse-cache integrations
are documented with actual inspected revisions in [KIRA integration](KIRA_INTEGRATION.md).

## Execution and performance

The redistributable build detects AVX2 with OS support or NEON at runtime.
x86_64 fragment input uses KIRA SIMD delimiter scanning. The aarch64 source
uses a checked NEON intrinsic kernel with scalar tail handling. NEON,
Windows and macOS runtime verification remain open.

Fragment TSV validation and filtering stream the input. Sorting and
deduplication spill runs to a private temporary directory and merge at most
16 at a time. Cache building, collection of unique paired alignments, and
sparse counting still have in-memory state proportional to input rows,
distinct fragments or sparse entries. Borrowed matrix and QC iteration avoids
a second fragment copy. Safe cache opens require an additional cache-size
temporary copy. There is no global memory-limit scheduler or OpenMP-style
parallel scaling result.

[Performance](PERFORMANCE.md) provides timings, RSS, cache and staging
sizes, fixture hashes, and independent correctness checks for two release
snapshots and the single-command pipeline. The latest AVX2 synthetic matrix
workload measured 258 ms and 73.4 MiB median peak RSS for one million rows,
one thousand cells and five thousand peaks. Cold-source opening measured
62.4 ms. A public PBMC subset with 812,433 fragments and 45,705 raw
barcodes matched all 2,329 named insertion entries from SnapATAC2 2.10.0.
On that specific exported-matrix workload, median wall time was 207 ms
versus 1,160 ms and median peak RSS was 55.4 MiB versus 321.7 MiB. SnapATAC2
produced a smaller persisted fragment file. Larger biological datasets,
other competitors and total temporary disk high-water use remain unmeasured.

## Verification and release status

The Linux x86_64 debug and release suites passed 53 module tests, four
public CLI tests and one doctest under the pinned toolchain. Public evidence
includes named peak counts, overlap and barcode queries, unknown coordinate
rejection, workflow filtering, and repeated barcodes kept separate across
four samples through pseudobulk and differential testing. Binary cache
checks include 7,350 query comparisons and index corruption with a repaired
checksum. Tested sparse numerical comparisons used SciPy 1.16.3 and NumPy
2.3.5, with two singular values and the leading subspace agreeing within
the tested tolerance of `1e-10`. Scheduled fuzzing, Miri and independent
biological golden suites are pending.

Local dependency review used Cargo Deny and Cargo Audit with a RustSec
database dated 2026-12-08 and checked all 119 locked registry packages for
yanks against the locally available index. Advisory, source and license
checks passed within those snapshots. Cargo Deny emitted a multi-version
warning for `syn`, from the Windows dependency path and Clap derive.
Fresh remote checks and external advisory coverage of the toolchain remain
open.

The repository contains pinned CI, security and gated publication workflows.
The Linux archive was extracted and smoke tested. Its checksum validated.
Cargo packaged and compiled the source crate and reached the explicit
no-upload exit of the crates.io publication dry run. An inclusion allowlist
keeps local build and release archives out of the source crate. Hosted
Actions, OIDC registration, other runtime platforms and live publication
remain unverified. See [Release candidates and publication](RELEASING.md).

## Remaining scope and optimization

H5AD, 10x HDF5, CRAM fixture validation, TBI/CSI and BigWig output, KREF
adapters, a raw FASTQ workflow, automatic cell calling, multi-library cache
assembly and cross-modal RNA/ATAC output remain open. Conventional motif
enrichment is available given supplied occurrences. Motif scanning and
chromVAR deviations are separate work. Batch-adjusted differential
designs, profiling across architectures, additional competitor runs, fully bounded
cache and sparse construction, and thread-count validation are required
before claiming the production milestone.

Measure parsing and sorting cost on real, permission-cleared datasets,
then test spillable cache construction and cell-partitioned sparse
accumulation. Validate any new algorithms on competing counting modes and
tied or nested regions before making performance claims.

## Functional commits

- `1514352` implements fragment processing and indexed storage.
- `ae7f38a` implements sparse accessibility analysis and CLI workflows.
- `fa1d273` configures CI and release packaging.

Release infrastructure and the measured evidence are tracked in separate
local commits. The workspace has not been pushed or published.
