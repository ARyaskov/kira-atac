# Exploratory peak-count separation

Use `call-cells --input fragments.tsv.gz --peaks peaks.bed --sizes sizes.tsv
--peak-count-split --out calls` or add `--peak-count-split` to `run`.
Alternatively pass `--barcode-counts --input calls/qc/cells.tsv` instead
of fragments, peaks and sizes. The exact tab-separated header is
`barcode`, `fragments`, `fragments_in_peaks`. Use one unique row per
observed barcode from the same library with positive depth. Each fragment
body contributes at most one hit even if it intersects several peaks.
Both input modes enforce `--max-axis` for barcode counts. Peak sets,
genome builds and deduplication must match the counts being supplied.

Fit one library at a time without labels. Exclude counts below 10 from
fitting. Maximize the between-group sum of squares of log10 peak counts
over splits with at least 20 observations on each side. Keep equal counts
together. Choose the lower boundary in case of an exact tie. Require a
tenfold separation of geometric means. The minimum for selection is
the rounded-up geometric midpoint, floored at 100 hits. Require at least
20 selected barcodes. The CLI refuses an unsupported split. Subsequent
QC filtering may remove additional barcodes. The selection JSON reports
both log means, the fitting population and the minimum.

This is a depth-sensitive heuristic. It can reject rare cells and low-depth
libraries, select doublets or separate two background populations. For
example, 20 background barcodes with 10 hits and 20 with 100 hits pass
the separation rule with 20 false calls. No p-values, q-values or FDR
guarantee apply. Do not tune the threshold on evaluation labels. Consider
independent cell lists, explicit QC and separate doublet detection.

## Validation

`scripts/check_peak_count_split.py` independently minimizes within-group
error with NumPy, checks each decision, and compares the empirical caller
using half of labelled negatives for calibration (seed 83261). The split
sees no labels or controls. The table reports all eligible negatives for
the split, including controls reserved for the empirical comparison.
The script also supplies a common evaluation subset excluding controls.
Each run of the empirical method at the default q threshold returned zero
calls. Agreement with a producer using peak information is not an
independent validation. The two ATAC chemistries share a nuclei preparation.
The v1 data informed development. The rule was fixed before scoring v1.1
and the separate Multiome library.

| Dataset | Minimum | Positive matches | Negative matches called | Calls without a label |
| --- | ---: | ---: | ---: | ---: |
| PBMC v1 | 290 | 410 / 413 | 62 / 151275 | 0 |
| PBMC v1.1 | 303 | 482 / 484 | 147 / 219296 | 0 |
| PBMC Multiome | 461 | 11550 / 11921 | 107 / 595431 | 507 |

For v1.1 the full fragment stream with published peaks matched the
summary threshold and confusion counts. Observed interval ends were
used as minimum contig sizes for that overlap-only check.

The RNA proxy uses the raw Gene Expression rows, with at least 1000
UMIs and 500 detected genes for positives and at most 10 UMIs for
negatives. Withhold intermediate profiles and missing RNA columns.
Producer cell flags are ignored here. All positives count toward recall.
Negatives require ATAC depth. The RNA criteria can miss true nuclei and
ambient RNA can make them ambiguous. The 507 unclassified calls cannot
be assigned a false discovery status. A separately labelled mixture of
known cells and empty partitions is still needed.

~~~sh
python scripts/check_peak_count_split.py target/debug/kira-atac v1.singlecell.csv
python scripts/check_peak_count_split.py target/debug/kira-atac v11.singlecell.csv
python scripts/check_peak_count_split.py target/debug/kira-atac v11.singlecell.csv --raw-qc calls/qc
python scripts/check_peak_count_split.py target/debug/kira-atac pbmc_unsorted_10k_per_barcode_metrics.csv \
  --raw-matrix pbmc_unsorted_10k_raw_feature_bc_matrix.h5
~~~

- [ATAC sources](PUBLIC_ATAC_CHEMISTRY_VALIDATION.md)
- [10x cell calling](https://www.10xgenomics.com/support/software/cell-ranger-atac/latest/algorithms-overview/algorithms-overview)
- [ARC metrics](https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_unsorted_10k/pbmc_unsorted_10k_per_barcode_metrics.csv)
- [ARC raw matrix](https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_unsorted_10k/pbmc_unsorted_10k_raw_feature_bc_matrix.h5)

## Independent retention threshold and thinning

`call-cells --min-frip` applies the same fragment-body QC filter as
`run`. It changes `retained` after selection and leaves `called_cell`,
the fitted threshold, and empirical ranks unchanged. Use `retained`
when transferring the filtered set. This feature requires a threshold
specified for the assay and peak universe.

`scripts/check_cell_dilution.py` adds 484 simulated ambient barcodes
to the full PBMC v1.1 table. Each has the depth of a producer-labelled
cell and independent peak-hit probability 0.02. The test thins hits
and misses independently and refits the split without labels. It
checks every retained barcode against exact integer arithmetic for a
prespecified FRiP threshold of 0.1. Positives lost during thinning still
count toward the denominator.

| Retained depth | Minimum hits | Producer positives retained / 484 | Simulated ambient calls / 484 | Simulated ambient retained | Producer negatives retained |
| --- | ---: | ---: | ---: | ---: | ---: |
| 100% | 164 | 482 | 398 | 0 | 214 |
| 50% | 148 | 482 | 303 | 0 | 147 |
| 25% | 316 | 479 | 4 | 0 | 57 |
| 10% | 182 | 474 | 3 | 0 | 44 |
| 5% | 109 | 471 | 3 | 0 | 37 |
| 1% | Unsupported | NA | NA | NA | NA |

A high-depth background can move the split and produce many false calls.
The nonmonotonic thresholds reflect changes in the fitted populations.
The simulated ambient profile is deliberately distinct from the cell
profile. More heterogeneous real backgrounds may survive this filter.
These are single-seed stress tests and do not establish a universal
FRiP cutoff.

~~~sh
python scripts/check_cell_dilution.py target/debug/kira-atac v11.singlecell.csv
~~~
