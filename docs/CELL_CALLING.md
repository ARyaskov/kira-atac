# Cell calling and barcode QC

`run` uses one sample and library. Each barcode observed in the fragment
input has one QC row. By default, the matrix contains observed barcodes
that pass the configured QC thresholds. Supply a list of called cells
or enable empirical calling to record a biological cell call.
For exploratory selection without controls, see
[peak-count separation](PEAK_COUNT_SPLIT.md). It does not produce p-values.

## Import a callset

Pass `--cell-barcodes filtered_peak_bc_matrix/barcodes.tsv` to use a
Cell Ranger callset. A list can be plain text or gzip and must contain one
barcode per line, with no header. Matching is exact, including suffixes.
Duplicates and a callset with no match cause an error. The report records the
number of callset entries absent from the fragments. Imported calls mark
biological cells before the additional QC and doublet filters are applied.
Use a list from the same sample and library.

## Empirical calling

Supply `--background-barcodes background.tsv` for a conservative statistical
cell call against barcodes independently identified as background in the
same library. This mode uses fragment-body FRiP as its score and should use
a predeclared peak set. Select the background without choosing controls for
low FRiP on the same peak set. Such selection would bias the calibration.

Depth bins are fixed to `[2^j, 2^(j+1))` fragment rows for nonnegative integer
`j`. For a candidate with score `s` and `B` controls in its bin, the one-sided
rank p-value is `(1 + count(control_score >= s)) / (1 + B)`. The comparison
uses exact ratios and treats ties conservatively. Barcodes within a bin must
be exchangeable under the background null. Match chemistry and library
processing, and check for depth differences within a bin. Under this null
the rank p-values are marginally valid. Shared controls induce dependence,
so the adjustment uses Benjamini–Yekutieli across all candidates in the library.
Candidates in bins without controls contribute p = 1 to the correction and
report an unavailable result. Calls satisfy `q <= --cell-call-max-q` (default 0.05).
A finite control set puts a lower bound of `1 / (1 + B)` on its p-values.
Small control sets and low-signal cells can have limited power.

Use `--cell-call-exact-depth` to require identical FRiP denominators,
or set `--cell-call-depth-bins-per-octave` above one to split each
doubling interval into narrower fixed bins. Declare the depth policy
before inspecting enrichment. Narrow bins can leave fewer eligible controls.
The report records the chosen policy and an optimistic lower bound on
attainable BY-adjusted p-values computed from all candidate-specific
control counts. The CLI warns when no candidate can attain the requested
threshold, even before considering the observed FRiP scores.

Use `--cell-call-beta-binomial-diagnostics` to examine evidence for
overdispersion in the known background. For controls with at least two
fragment rows, the report averages `x/n` and `x(x-1)/(n(n-1))` across
barcodes, weighting each barcode equally. Under a common beta-binomial
model, these estimate the first and second moments of the latent per-cell
peak probability. The reported `rho` is the moment estimate of
intraclass correlation. A positive estimate strictly below one supports
finite method-of-moments shape parameters. Low-control and boundary
estimates can leave those fields undefined. Depth-dependent rates, selected
controls and dependencies between fragment rows can invalidate the model.
The diagnostic does not change ranks, p-values, or cell calls.

This is one assay-conditional outlier test. Biological sensitivity and
specificity require validation on a held-out experiment. Cell Ranger's
mixture calling, multi-assay inference, and demultiplexing follow their own
models. See [Bates et al. on calibration ranks](https://arxiv.org/abs/2104.08279)
and [Benjamini and Yekutieli on dependent tests](https://doi.org/10.1214/aos/1013699998).

## QC and doublets

`--min-fragments`, `--min-frip`, `--min-insertion-frip`, and
`--min-tss-enrichment` are inclusive lower bounds. The two FRiP values
measure different units. Insertion FRiP needs Tn5-adjusted fragments.
`--max-blacklist-fraction`, `--max-mitochondrial-fraction`, and
`--max-nucleosome-signal` are inclusive upper bounds. Fractional thresholds
use a 0 to 1 scale. Configure literal mitochondrial names with
`--mitochondrial-contigs`. An unavailable required metric excludes that barcode
and records its reason.

A separate method can flag potential doublets through `--doublet-barcodes`.
An optional `--flag-doublets-above-fragments` threshold flags unusually deep
barcodes as candidates and also affects deep singlets. A flag affects retention
only with `--exclude-doublets`. Multiple criteria may flag one barcode.

QC exports `barcode_decisions.tsv` with call status, retention, doublet flags,
calibration evidence and every exclusion reason. `filtering_reasons.tsv`
retains the legacy first-reason view. `cell_selection.json` records the calling
method, thresholds and distinct totals for observed barcodes, called cells
among observed barcodes, and retained barcodes. Without a calling method the
called count is null. Use the matrix's emitted barcode axis to identify the
retained cohort.

## Producer comparison on a public PBMC prefix

`scripts/check_cell_calling.py BINARY PREFIX FILTERED_MEX_ARCHIVE PEAK_BED`
uses the bounded [public 10x PBMC fixture](PEAK_VALIDATION.md). Half of
the observed barcodes absent from the producer callset are assigned to
calibration with a fixed random seed. The other 22,611 are held out
alongside 484 producer-called barcodes. The independent verifier computes
ranks as exact rational FRiP scores and repeats the BY calculation,
including untestable candidates, for the three depth policies.

| Depth matching | Producer calls testable | Held-out nonproducer barcodes testable | Total calls at q <= 0.05 |
| --- | ---: | ---: | ---: |
| One bin per doubling | 391 of 484 | 22,610 of 22,611 | 0 |
| Four bins per doubling | 244 of 484 | 22,607 of 22,611 | 0 |
| Exact depth | 9 of 484 | 22,551 of 22,611 | 0 |

All three policies matched the independent arithmetic. The minimum
attainable q-value across all candidates was approximately 0.000942.
That global floor does not guarantee usable coverage or power at any
specific cell depth. This single-library comparison uses producer peaks
and callset labels, so it measures neither biological sensitivity nor
specificity. For this fixture a matching external callset is appropriate
when retaining producer-called cells is the goal.

## Interpreting an empty result

The global `cell_call_minimum_attainable_q` is a nominal lower bound.
It assumes every candidate can exceed every matched control. A control
with FRiP 1 cannot be exceeded. The diagnostic
`cell_call_optimistic_upper_bound` counts the maximum calls possible
when every matched candidate has FRiP 1, with the observed control ties,
depth bins, BY family size and user threshold held fixed. Unmatched
barcodes remain untestable. `cell_call_testable_barcodes` gives the
number with at least one matched control. Both values are null when
empirical tests are disabled.

For one candidate with 99 controls all at FRiP 1, the nominal floor is
0.01. The best possible empirical p-value is 1, giving zero possible
calls at 0.05. A zero upper bound is a resolution warning. It says
nothing about the presence of cells. See the [two full-depth libraries](PUBLIC_ATAC_CHEMISTRY_VALIDATION.md).
