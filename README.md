# kira-atac

Use `kira-atac` to measure chromatin accessibility in bulk or single-cell
ATAC-seq, including the ATAC component of multiome experiments. The CLI and Rust
library turn paired-end fragments into quality metrics, coverage tracks and sparse
region-by-cell matrices.

## Installation

Install from [crates.io](https://crates.io/crates/kira-atac) with Rust 1.100.1 or newer and a C compiler.

```sh
cargo install kira-atac --locked
kira-atac --help
```

This development release has been tested on Linux x86_64 AVX2 and macOS aarch64 NEON. The library
detects AVX2 or aarch64 NEON before entering hardware-specific parsing kernels.
See [compatibility](docs/COMPATIBILITY.md) and the
[engineering report](docs/ENGINEERING_REPORT.md) for the current scope.

## Build

```sh
cargo build --release --locked
cargo test --locked
```

The repository pins Rust 1.100.1 with Edition 2024. The alignment dependency
builds a bundled C compression library and needs a working platform C
toolchain. Indexed fragment export needs HTSlib `bgzip` and `tabix` on PATH.
For [H5AD and Zarr](docs/INTERCHANGE.md), build with
`cargo build --release --locked --features native-anndata` and pass
`--native`. The default bridge and 10x HDF5 exchange use Python.
Some independent validation scripts also use R.

## Fragment-first workflow

```sh
kira-atac validate --input fragments.tsv.gz
kira-atac import-fragments --input fragments.tsv.gz --output sample.katac \
  --sample sample-a --library library-a --reference assembly-v1 \
  --coordinates tn5-adjusted --sizes genome.sizes

kira-atac query --input sample.katac --contig chr1 --start 10000 --end 11000 --output -
kira-atac query --input sample.katac --barcode AAAC-1 --output cell.tsv
kira-atac qc --input sample.katac --peaks peaks.bed --blacklist blacklist.bed \
  --sizes genome.sizes --tss tss.bed --out qc
kira-atac matrix --input sample.katac --type peaks --features peaks.bed \
  --counting insertion --format kira-mex --out peak_matrix
kira-atac tfidf --input peak_matrix --method signac-1 --out normalized
kira-atac lsi --input normalized --components 20 --out lsi
```

Use `--coordinates tn5-adjusted` only when the source contract establishes that
the fragments are already adjusted. Cache coordinates are zero-based and
half-open, contig names are matched literally, and insertion counting uses
the first and last represented bases. The reference label is supplied by the
caller. Genome sizes check names and coordinate bounds. Supply peaks, TSS
sites and blacklist intervals from the same verified assembly.

The fragment TSV has five columns for contig, start, end, barcode and read
support, with optional strand in column six. Read support remains separate
from fragment rows. If several records describe the same fragment, run
`dedup` before import to count one row per coordinate, barcode and strand key.
Use a separate cache for each sample and library. Declare
`--deduplication collapsed` on import only when the source has been
collapsed. Unknown and uncollapsed inputs report `NA` for the duplicate
fraction. Read support in excess of the row count is reported separately.

Use `run --cell-barcodes` with a filtered barcode list or supply independent
background controls for [empirical calling](docs/CELL_CALLING.md).
For exploratory recovery, see the [peak-count split and its measured error tradeoffs](docs/PEAK_COUNT_SPLIT.md).
The default filter retains observed barcodes by QC thresholds.
For a prespecified rule trained on another library, see
[barcode calibration and low-depth sensitivity](docs/FROZEN_CELL_CALIBRATION.md).
See the [PHAGE-ATAC transfer check](docs/DROPLET_OCCUPANCY_VALIDATION.md)
for independent protein evidence and limitations at low depth.
For plate assays with physical empty wells, use
[`call-wells`](docs/INDEPENDENT_ATAC_LABELS.md) with matching depth units. Use
`call-peaks --method local` with masks for [local enrichment](docs/PEAKS.md).
For a single-pass FRiP test use `call-cells` with known background
barcodes. At q <= 0.05 the empirical test selected zero cells in both
[full-depth PBMC libraries](docs/PUBLIC_ATAC_CHEMISTRY_VALIDATION.md).
Check control coverage before interpreting an empty call set. The
[primary chromosome benchmark](docs/PEAK_DONOR_VALIDATION.md) uses
external labels and `call-peaks --method local --adjusted-fragments`.
[Stratified background bounds](docs/LOCAL_PEAK_BACKGROUND.md) are optional.
Their conservative adjustment returned no peaks on the 10x v1.1 test library.
The [external DNase comparison](docs/EXTERNAL_PEAK_RECOVERY.md) measures
how many independently identified accessible sites each policy recovers.

Use `lsi --counts --input peak_matrix --components 20 --out lsi` to avoid
materializing normalized entries. The command fails on nonconvergence
unless `--allow-unconverged` is explicit. The combined workflow accepts
`--lsi-components` independently of `--tfidf`.

## Larger libraries and reference projection

Use [external sorting](docs/STREAMING.md) for fragment import. The sort
budget covers run payloads. Dictionaries, I/O buffers and scratch files
are additional. The `--sorted` shortcut verifies full KATAC order. Batch
queries reuse the validated cache and emit repeated hits in request order.
Matrix construction processes blocks of cells in barcode order. Use
`--threads` and `--block-cells` for parallelism and working set size.

```sh
kira-atac query --input sample.katac --regions regions.bed --output regions.tsv
kira-atac query --input sample.katac --barcodes cells.txt --output cells.tsv
kira-atac export-fragments --input sample.katac --index tbi --output indexed.tsv.gz
kira-atac fit-lsi --input peak_matrix --components 20 --method signac-1 --model atlas.kmp
kira-atac project --input query_counts --model atlas.kmp --out projected
```

Projection applies the reference IDF and component loadings to raw counts.
It aligns reordered peaks by ID and interval, checks the reference and
counting contract, and rejects missing or extra peaks, binary assays,
pseudobulk groups and newly detected peaks with undefined reference IDF.
The result is `projected/embeddings.tsv`. The [numerical regression](scripts/check_lsi_cluster.py)
compares clustered subspaces and held-out projection against NumPy.

## Matrix exchange

```sh
kira-atac import-matrix --format 10x-arc --input filtered_feature_bc_matrix \
  --sample sample-a --library library-a --reference GRCh38 --out paired
kira-atac export-matrix --format 10x-arc --input paired --out roundtrip
kira-atac interchange --from kira-mex --to h5ad --input peak_matrix \
  --tfidf normalized --lsi lsi --obs qc/cells.tsv --out peaks.h5ad
```

See [10x MEX](docs/TENX.md) for modality handling, [matrix exchange](docs/INTERCHANGE.md) for AnnData and
[supported formats](docs/COMPATIBILITY.md) for coordinate conventions.
The [QC comparison](docs/QC_VALIDATION.md), [matched motif analysis](docs/MOTIFS.md)
and [bulk validation](docs/BULK_VALIDATION.md) describe assumptions and tests.

## Paired alignments

See [alignment conversion](docs/ALIGNMENTS.md) for name ordering, clipping,
mate barcodes, filtering reports and scratch space.

```sh
kira-atac fragments --input aligned.bam --barcode-tag CB --min-mapq 30 \
  --tn5-shift --output fragments.tsv.gz
```

Use `--bulk-barcode` for a library without cell barcodes. The conversion joins
primary mate records on read group and template name, determines the reference
span using CIGAR and collapses exact coordinate and barcode duplicates.
See [compatibility](docs/COMPATIBILITY.md) for filtering and the coordinate
contract.

## Sample-level analysis

Use the same verified reference, features and counting units for each input
matrix. Sample labels scope repeated barcodes. The merge command writes the
namespaced cell IDs, original barcodes, sample labels, library IDs and
namespaces in `cells.tsv`. Technical libraries of the same biological sample
aggregate into one sample by default. Use `--multiplexed` only with independently
verified barcode assignments. Maintain donor IDs in sample metadata.
Keep `groups.tsv` with the pseudobulk count bundle. `members.tsv` records the
retained cells. See [differential calibration](docs/DIFFERENTIAL_CALIBRATION.md)
for the limitations of estimated dispersions and sparse paired designs.
The [paired comparison](docs/POWER_PAIRED_NB.md) measures statistical power
against Bioconductor. Use a [directional test](docs/POWER_DIRECTIONAL_NB.md)
only when the direction was fixed before examining the contrast.
For a two-sided design, review the experimental
[moderated QL estimator](docs/MODERATED_QL.md),
[power comparison](docs/MODERATED_POWER.md) and
[donor influence check](docs/DONOR_GUARD_VALIDATION.md).
At eight pairs the guarded mode made discoveries in 9 of 64 clean
global-null simulations at nominal 5% FDR. Keep moderation exploratory.
With independent negative-control cohorts, use [cohort calibration](docs/COHORT_CALIBRATION.md)
via `--nb-null-summary` and `--nb-null-reference`. This optional step
limits complete-null errors under exchangeability. Check the
[power and false discovery results](docs/COHORT_POWER.md) before use.
Sparse effects at four pairs remain difficult to detect.

```sh
kira-atac merge-matrices --input donor-a=matrix-a --input donor-b=matrix-b \
  --out merged
kira-atac pseudobulk --input merged/counts --metadata merged/cells.tsv \
  --out pseudobulk
```

For differential testing, provide a `samples.tsv` keyed by `sample_id`,
one pseudobulk column per independent sample, and at least two samples
per tested group by default.

```sh
kira-atac differential --input pseudobulk --metadata samples.tsv \
  --contrast condition,treated,control --out differential.tsv
```

For a grouped comparison, select a single population with
`--stratum cell_type=B_cell`. The default test permutes sample labels.
Use `--method negative-binomial` for batch, covariate or paired designs.
See [differential accessibility](docs/DIFFERENTIAL.md) for assumptions,
controls and export for external analysis.

Keep `matrix_metadata.json` with the matrix. Import and run accept
`--reference-fasta` together with `--sizes` to verify named sequences.
Without a FASTA, equal lengths and reference labels provide weaker
evidence. Legacy inputs require an explicit `--allow-legacy` for
merge, pseudobulk and differential analysis.

## Operational limits

Global `--max-entries` and `--max-axis` apply to imported count and normalized
matrices. `--max-workers` caps matrix and permutation threads.
`--memory-budget` caps the configured sort and LSI workspaces. It does not
bound total resident memory. `--max-spool-bytes` limits each temporary
Matrix Market body during block export, independently of cache snapshots,
alignment sorting, and final compressed files. Reserve temporary space
for these operations. `--max-temp-bytes` accounts for cumulative scratch
writes across stages. On Linux and macOS `--max-rss-bytes` checks peak
RSS at native checkpoints. See [resource limits](docs/PERFORMANCE.md)
for coverage and limitations.

## Documentation

- [Compatibility and command semantics](docs/COMPATIBILITY.md)
- [KATAC v1 and v2 binary formats](docs/KATAC_FORMAT.md)
- [KIRA dependencies and integration](docs/KIRA_INTEGRATION.md)
- [Statistical methods](docs/STATISTICS.md)
- [Measured performance](docs/PERFORMANCE.md)
- [Release candidates and publication](docs/RELEASING.md)

Licensed under [MIT](LICENSE).
