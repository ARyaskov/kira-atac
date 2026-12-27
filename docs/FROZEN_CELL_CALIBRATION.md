# Cross-library cell calibration

The training table is a tab-separated file, optionally gzip compressed.
Use one independent library per file with the exact columns below.

~~~text
library  barcode  fragments  fragments_in_peaks  label  strata
~~~

Use `cell`, `background` or `unknown` for the label. Strata are
comma-separated reporting groups. Count fragment bodies only once per
peak union. Match peak definition, depth, genome, assay and deduplication
to the application setting. Training on output from the classifier under
test invalidates the interpretation. No cell flags are needed at application.

~~~sh
python scripts/calibrate_cells.py fit training.tsv.gz model.json --source RNA-proxy
python scripts/calibrate_cells.py evaluate target/debug/kira-atac holdout.tsv.gz model.json
kira-atac call-cells --barcode-counts --input cells.tsv --library independent \
  --cell-calibration model.json --out calls
~~~

`run` also accepts `--cell-calibration` with its library argument.
The CLI requires a distinct library ID, validates the model, compares
integers exactly and records the rule in `cell_selection.json`. It
cannot detect a renamed training sample. It never refits on the target.
No per-cell p-values or q-values are assigned.

The training grid crosses 5, 10, 20, 50, 100, 200, 500 and 1000 hits
with FRiP thresholds from 0% through 80% in 10-point increments.
Maximize recovered cells subject to a one-sided exact binomial upper
limit on the false positive probability in observed negative controls.
Bonferroni covers all 72 candidates simultaneously (95% confidence,
maximum FPR 0.001 by default). Resolve ties by fewer false calls, then
higher count and FRiP thresholds. Refuse unsupported targets.
The bound assumes independent representative controls and applies to
the training population. It is not target FDR. Held-out intervals are
pointwise 95% Clopper-Pearson intervals, conditional on the library.
They ignore donor and barcode dependence. All positives, including those
with zero ATAC depth, enter recall. Negatives need positive ATAC depth.

## ARC validation

Use the 10x Cell Ranger ARC 2.0.0 raw HDF5 and per-barcode metrics for
each dataset with its original library identifier.

~~~sh
python scripts/arc_cell_labels.py metrics.csv.gz raw.h5 LIBRARY labels.tsv.gz
python scripts/check_cell_calibration.py target/debug/kira-atac
~~~

Only the raw Gene Expression rows determine proxy labels. Coalesce
duplicate entries, discard stored zeros and join by exact barcode.
At least 1000 UMIs and 500 genes mark positives. At most 10 UMIs mark
negatives. Other profiles or missing RNA columns stay unknown.
The assay provides orthogonal evidence with shared capture effects.
Neither cell loading nor droplet emptiness was observed directly.

The [unsorted PBMC training library](https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_unsorted_10k/pbmc_unsorted_10k_raw_feature_bc_matrix.h5)
gave 500 minimum peak fragments and 0% minimum FRiP. The rule selected
11,530 of 11,921 RNA positives and 84 of 595,431 observed RNA negatives.
The simultaneous training upper bound was 0.01975%.

In the [granulocyte-sorted holdout](https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_raw_feature_bc_matrix.h5)
the frozen operating point recovered 2,615/2,712 positives (96.42%,
95% interval 95.65–97.09%) and selected 5/390,943 negatives (0.00128%).
Another 48 calls lacked definitive proxy labels. The libraries use
producer peak counts. Transfer includes changes in their peak universes.
This is a library holdout, with no claim of donor independence.

| Fragment depth | RNA positives selected |
| --- | ---: |
| 1 to 99 | 0 / 34 |
| 100 to 999 | 12 / 74 |
| 1000 to 9999 | 501 / 502 |
| At least 10000 | 2102 / 2102 |

Overlapping RNA detection groups included CD3D (1108/1143), MS4A1
(209/215), NKG7 (515/548), LYZ (1405/1468), CLEC4C (41/41) and HBB
(0/1). These are individual detected transcripts, not validated cell
types. PPBP had no eligible positives. Small groups do not establish
sensitivity for rare cells. Low-depth positives remain especially
vulnerable. Avoid transferring these thresholds to shallow libraries.

- [Training metrics](https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_unsorted_10k/pbmc_unsorted_10k_per_barcode_metrics.csv)
- [Holdout metrics](https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_per_barcode_metrics.csv)

## Matching a planned reduction in ATAC depth

Use `--retain-percent` when the expected retained fragment fraction
relative to an independent labelled library is known before evaluation.
Supply an integer from 1 to 100. The seed defaults to 78261. The model
records the sampling fraction, seed and NumPy version in the label source
when subsampling is used. Preserve the training file and its row order.
Apply the resulting model directly to the target counts at their observed
depth. Do not thin the target again.

~~~sh
python scripts/calibrate_cells.py fit training.tsv.gz shallow.json \
  --source ARC-RNA-proxy --retain-percent 10 --seed 78261
python scripts/check_cell_depth_transfer.py target/debug/kira-atac \
  training.tsv.gz holdout.tsv.gz model.json
~~~

Here `model.json` is the full-depth model. The benchmark thins the
training and holdout libraries with independent random streams. For
each barcode it draws two independent binomial counts for fragments
inside and outside the fixed peak union. It keeps the original RNA
labels. Positives with zero remaining fragments stay in the denominator.
Only negatives still observed in ATAC enter the background rate.
The full-depth and newly trained policies see identical holdout counts.
The default confidence and maximum background rate remain unchanged.

| Retention | Training policy | Minimum peak fragments | RNA positives retained | Observed RNA negatives selected | Unknown calls |
| --- | --- | ---: | ---: | ---: | ---: |
| 10% | Full | 500 | 2253 / 2712 | 0 / 120763 | 22 |
| 10% | Matched | 50 | 2616 / 2712 | 5 / 120763 | 49 |
| 1% | Full | 500 | 1 / 2712 | 0 / 22218 | 0 |
| 1% | Matched | 10 | 2580 / 2712 | 1 / 22218 | 46 |

These are paired sensitivity checks on one random draw per depth in
NumPy 2.5.5. All fits selected zero minimum FRiP. The experiment
conditions on full-depth peaks and independently discarded fragments.
A new shallow assay can also change peak discovery, molecular complexity
and ambient contamination. Confirm transfer with separate controls at
the intended chemistry and depth. Choosing a retention fraction by
holdout performance invalidates its use as independent evidence.
