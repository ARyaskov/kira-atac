# Matched motif overrepresentation

The default motif analysis tests each supplied motif with an upper
hypergeometric tail on the selected subset and declared peak universe.
The matched test conditions on GC content, width, baseline accessibility,
mappability and promoter status.

```sh
kira-atac motif-enrichment --background universe.txt --selected selected.txt \
  --occurrences motif_occurrences.tsv --peak-covariates covariates.tsv \
  --balance-out balance.tsv --permutations 19999 --seed 81 --out enrichment.tsv
```

Use one row per peak in the supplied universe. The six TSV columns are
`peak_id`, `gc`, `width`, `accessibility`, `mappability` and `promoter`.
GC and mappability are fractions in [0, 1], width is the positive number
of bases and accessibility is a finite, nonnegative baseline measurement
in consistent units. Use promoter value 1 or 0. Use the same reference,
annotation and accessibility units across the rows. Define accessibility
from predeclared measurements independent of the contrast that produced
the selected peaks. The CLI rejects missing, duplicate and out-of-universe
covariate records and selected peaks without controls.

With the default matching grid, GC and mappability use ten equal-width
bins each. The final bin includes 1. Widths start at one base and use
500-base bins. Baseline accessibility uses unit-width bins after
`log2(1 + accessibility)`. Promoter status must match exactly. Customize
these with `--gc-bins`, `--mappability-bins`, `--width-bin-bp` and
`--accessibility-log2-bin`. Set the matching grid before inspecting motif
significance. Coarser bins allow more controls while increasing residual
imbalance.

The matched universe includes all members of strata containing at least
one selected peak and at least one control. Each random draw independently
samples the observed number of selected labels uniformly without
replacement within each retained stratum. Enrichment is the total number
of selected peaks containing each motif. Count draws that reach or exceed
the observed total and use the plus-one correction. The smallest possible
p-value is `1 / (permutations + 1)`. All input motifs enter BH correction,
including motifs absent from the matched universe. The result retains the
original columns. Background counts refer to the matched universe in this
mode.

Use `--motif-universe motif_ids.txt` with either test to declare a panel
before scanning peaks. Supply one unique identifier per line. Motifs with
no occurrences are reported with p = 1 and count toward the BH family.
The CLI rejects occurrence IDs outside the declared panel. Without a panel,
the family comes from the occurrence table.

The balance report gives covariate means in the selection, in all original
controls and in the matched controls. Matched controls are weighted by the
selected fraction assigned to their stratum, divided by the available
controls in that stratum. Standardized mean differences use the pooled
unmatched population standard deviation for both comparisons. Constant
pooled measurements are reported as `NA` in the standardized columns.
Signed mean differences remain available on the input covariate scale.
Diagnostic labels distinguish equal and differing constants and flag
standardized differences with magnitude exceeding 0.1. This threshold
is descriptive and does not modify the test. The report retains the random seed and bin settings in its first line.

The randomization test assumes label exchangeability conditional on the
strata. Correlated or overlapping peaks and confounding within coarse bins
can violate this assumption. Review the balance report and use an
independently defined peak universe with consistent callability. This test
measures motif occurrence overrepresentation. Motif activity deviations
and de novo motif discovery require different analyses.

## Numerical checks

On a synthetic 32-peak universe, a motif present in every member of the
selection's covariate stratum had classic p-value 0.00194660734149 and
BH q-value 0.00291991101224, matching R's hypergeometric tail and BH.
Matching yielded p-value 1 for that motif. A distinct motif present
in only the four selected peaks had conditional p-value 0.0155 at
19,999 draws, compared with exact enumeration of 1/70, approximately
0.01429. A fixture with unequal sampling fractions in two strata gave
0.01024 at 49,999 draws, compared with the exact conditional probability
0.01. These exercises check the discrete test under the stated null.
