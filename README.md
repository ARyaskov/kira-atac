# kira-atac

`kira-atac` is a Rust library and CLI for processing ATAC-seq fragments into
indexed caches, quality metrics, coverage and sparse accessibility matrices.
It supports paired-end bulk ATAC and single-sample, barcode-resolved scATAC,
snATAC and multiome ATAC fragment workflows.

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
toolchain. Python and R are optional tools for benchmarks or comparison.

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
  --counting insertion --format 10x --out peak_matrix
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
Use a separate cache for each sample and library.

Use `run --cell-barcodes` with a filtered barcode list or supply independent
background controls for [empirical calling](docs/CELL_CALLING.md). The
default filter retains observed barcodes by QC thresholds. Use
`call-peaks --method local` with masks for [local enrichment](docs/PEAKS.md).
See [peak concordance](docs/PEAK_VALIDATION.md) for the tested PBMC subset.

Use `lsi --counts --input peak_matrix --components 20 --out lsi` to avoid
materializing normalized entries. The command fails on nonconvergence
unless `--allow-unconverged` is explicit. The combined workflow accepts
`--lsi-components` independently of `--tfidf`.

## Paired alignments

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
namespaced cell IDs and their source sample labels in `cells.tsv`.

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

## Documentation

- [Compatibility and command semantics](docs/COMPATIBILITY.md)
- [KATAC v1 and v2 binary formats](docs/KATAC_FORMAT.md)
- [KIRA dependencies and integration](docs/KIRA_INTEGRATION.md)
- [Statistical methods](docs/STATISTICS.md)
- [Measured performance](docs/PERFORMANCE.md)
- [Release candidates and publication](docs/RELEASING.md)

Licensed under [MIT](LICENSE).
