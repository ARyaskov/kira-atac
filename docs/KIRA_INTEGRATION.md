# KIRA integration

The table is a historical snapshot. The latest executable checks cover
[locked and portable references](LOCKED_REFERENCE.md), [intervals](KIRA_INTERVALS_VALIDATION.md)
and [pair geometry](REAL_ATAC_ALIGNMENTS.md). The earlier local
`kira-reference` checkout is unavailable in the current workspace.
A GitHub repository lookup and registry search did not recover the
crate. KREF import remains unsupported. SAM sequence dictionaries and
locked Ensembl payloads verify separate reference formats.

The upstream table records default-branch commit lookups, the manifest version
and the relevant public interfaces found in the manifest, library entry point or
README. Release metadata and dependency versions come from the crates.io index
where available. Only the packages marked below are linked as KIRA dependencies.

| Project | Inspected revision | Manifest version | Integration |
| --- | --- | --- | --- |
| kira-intervals | `16c3a2c449757d19047c5114b6664bcf2b5c397f93d5f84987e9888a29baa90d` | 0.1.0 | Local checkout. `Interval`, `IntervalIndex::visit`, `EndpointIndex` and sorted coverage/merge operations match the general interval needs. The hosted connector returned 404 and the local crates.io index has no entry. |
| kira-reference | `d6bb9eac4d53acdbc2fb74c969ce642fbbca4cb779ae31f5348af040e1b86eb9` | 0.1.0 | Local checkout. `ReferenceDb` reads KREF with contig and annotation data, sequence identity and interval projection. The hosted connector returned 404 and the local crates.io index has no entry. |
| [kira_kv_engine](https://github.com/ARyaskov/kira_kv_engine/commit/0b27a4cbcd716c4805af39e609f0a3f86c10267b) | `0b27a4cbcd71` | 0.13.2 | `ExactU64Index`, membership modes and MPH backends. Packed barcode keys require defined suffix semantics and exact-membership checks before integration. |
| [kira-simd](https://github.com/ARyaskov/kira-simd/commit/abc71ac637f9145eecba001db751d8dd6cf80e05) | `abc71ac637f9` | 0.1.0 | `x86::avx2::find_byte` is used after runtime AVX2 detection. The published `arm::neon::find_byte` delegates to scalar, so the fragment reader uses a local NEON byte scanner. |
| [kira-fastq](https://github.com/ARyaskov/kira-fastq/commit/4d1ed9b6ea7ff55185b4a81be5a1402227a1373a) | `4d1ed9b6ea7f` | 0.5.0 | `FastqReader`, paired readers and validation are candidates after an assay-specific read layout and barcode contract are verified. |
| [kira-bam](https://github.com/ARyaskov/kira-bam/commit/f79077389293390ea979b2c8d85088ad1c005b90) | `f79077389293` | 0.6.0 | `BamReader`, `io::Record` and its matching noodles-sam record types provide alignment decoding. Pair eligibility and Tn5 shifting run in this crate. |
| [kira-ls-aligner](https://github.com/ARyaskov/kira-ls-aligner/commit/a5d84356231e7f6f04023f562936d6fcf8d7dbdd) | `a5d84356231e` | 0.9.0 | Alignment and reference indexing modules are candidates for a future explicitly validated FASTQ workflow. |
| [kira-bio-tools](https://github.com/ARyaskov/kira-bio-tools/commit/5726aa313d1027cbb3afa4eac267b69b87a74f49) | `5726aa313d10` | 0.11.0 | Alignment, reference and BGZF modules overlap lower-layer tools. Prefer their focused crates at boundaries that provide the required public API. |
| [kira-qc](https://github.com/ARyaskov/kira-qc/commit/4b9faf768905f8a35ff32c01c8e1b066361ae181) | `4b9faf768905` | 0.4.0 | FASTQ and FastQC-compatible metrics are suited to raw reads. The fragment QC metrics here operate on ATAC fragment rows. |
| [kira-scio](https://crates.io/crates/kira-scio/0.4.1) | published | 0.4.1 | Typed Peaks MEX import with strict ingestion reports and u64 or f64 data. |
| [kira-matrix](https://crates.io/crates/kira-matrix/0.1.0) | published | 0.1.0 | Validated CSC, five TF-IDF profiles, lazy LSI and sparse truncated SVD. |
| [kira-shared-sc-cache](https://github.com/ARyaskov/kira-shared-sc-cache/commit/138b23ed4c2e2f14e9991b508237d6a94cb8f93d) | `138b23ed4c2e` | 0.3.0 | Expression and organelle binary layouts use their own modality contracts. An accessibility layer needs explicit integer counts, coordinate feature metadata and distinct normalization provenance. |
| [kira-scg](https://github.com/ARyaskov/kira-scg/commit/3b7c934590958acc74d05f096b292464267be9c5) | `3b7c93459095` | 0.2.0 | `Dataset::new_integer` and feature typing preserve raw integer sidecars. RNA normalization, HVG, and gene-centered APIs need a modality-neutral boundary before use. |
| [kira-biodata-manager](https://github.com/ARyaskov/kira-biodata-manager/commit/47c66da226d6c81c33ad04315f6e6ab753b65c9d) | `47c66da226d6` | 0.4.0 | Bundle and assay catalog APIs are candidates for pinned reference and dataset acquisition with checksums and licenses. |
| [kira-vrs](https://github.com/ARyaskov/kira-vrs/commit/4a5d0529442a2a37bb481b38f9127626403c4094) | `4a5d0529442a` | 0.1.0 | Variation representation is outside fragment and sparse matrix construction. |
| [kira-spatial](https://github.com/ARyaskov/kira-spatial/commit/09f6a7070d77a3aa0771bd09de07031b96299247) | `09f6a7070d77` | 0.4.0 | Spatial CLI and workspace crates are downstream consumers. Coordinate feature metadata and sample identity need to survive the exchange. |
| [kira-spliceqc](https://github.com/ARyaskov/kira-spliceqc/commit/8fc91bcb9cbba8508ab009edb677b1df7aaec9a4) | `8fc91bcb9cbb` | 0.5.0 | Expression and transcript-specific QC are outside the fragment QC algorithms. |

## Dependency versions and direction

`kira-atac` links `kira-matrix 0.2.0`, `kira-scio 0.4.1`,
`kira-shared-sc-cache 0.3.0` and [kira-bam 0.6.5](https://crates.io/crates/kira-bam/0.6.5).
Native AnnData support uses `kira-matrix-io 0.1.0` directly for HDF5 and Zarr.
ATAC uses its own peak cache exporter and enables only the linalg and npz features of `kira-matrix`.
On x86_64 it also links `kira-simd 0.1.0`.
The direct `noodles-sam 0.96.0` dependency shares the SAM record types
used by `kira-bam`. When upgrading, check that `cargo tree --locked -i noodles-sam`
resolves a single version for both paths. `Cargo.lock` records resolved versions.

Use reference, intervals, BAM, SIMD and format crates as lower layers.
Downstream analysis, spatial and orchestration tools should use the public
ATAC library or explicit interchange files. If a lower layer needs a shared
format contract, define that contract in the lower layer to avoid a cycle.
The fragment cache is separate from the sparse count matrix.

The current BED adapter uses literal contig names and zero-based, half-open
coordinates. Supply annotations and genome sizes from the same assembly.
A cache's caller-provided reference label by itself cannot verify assembly
content. The historical interval and reference checkouts contained independent CLI tests
and query benchmarks. Remote test and benchmark inventories were not verified
for every project in the table.

Accessibility count matrices are features by cells and serialized as CSC
columns. MEX preserves this orientation. The [AnnData adapter](INTERCHANGE.md) exposes cells
as observations and peaks as variables, with a separate float layer for
TF-IDF. Sparse Matrix Market and NPZ exchange use `kira-matrix-io`.
Pseudobulk delegates checked summation to `group_columns`, while ATAC
metadata defines the sample and stratum for each column. Typed ARC
import uses `kira-scio` modality splitting with a shared barcode axis. KIRA cache adapters need compatible cell dictionaries, ATAC feature
metadata and exact integer counts. A future interval adapter should preserve
original feature row identity and handle nested overlap in half-open space.
