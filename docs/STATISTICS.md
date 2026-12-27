# Statistical and numerical methods

## TF-IDF

Let `x` be a feature-by-cell nonnegative count matrix, `N` the number of
cells, and `TF` a stored count divided by its cell's total. Empty columns
remain empty. For the four source-derived Signac profiles, `IDF = N / row_sum`
on rows with positive total.

| Profile | Stored value |
| --- | --- |
| `signac-1` | `log1p(TF * IDF * scale)` |
| `signac-2` | `TF * log1p(IDF)` |
| `signac-3` | `log1p(TF * scale) * log1p(IDF)` |
| `signac-4` | `x * IDF` |
| `kira` | `TF * scale * (1 + log((N + 1) / (prevalence + 1)))` |

Prevalence counts nonzero cells. The fitted parameter table retains feature
IDs, coordinates, the profile and scale. A versioned lineage record binds the
fitted weights to the assay context and the digest of their training counts.
Reusing legacy weights through `tfidf --idf` requires refitting the reference
because the unversioned table does not identify the assay. Reading older
normalized matrices for direct LSI remains supported. Projection matches complete feature
identities and rejects an observed Signac feature with undefined fitted IDF.
Normalized output uses real-valued Matrix Market in a separate directory.
[Signac 1.17.1 source](https://github.com/stuart-lab/signac/blob/1.17.1/R/preprocessing.R)

## LSI

The features-by-cells CSC is viewed as cells-by-features CSR without
copying entries. For this transpose, `kira-matrix` returns cell embeddings
U times the singular values and feature loadings V. The largest absolute
loading fixes each component sign. The input is uncentered. The default
seed is 0 and tolerance is 1e-8. Diagnostics report convergence, relative
residuals, orthogonality, seed and tolerance. The first convergence check
counts as one iteration. The workspace limit applies to the solver,
excluding input, label storage and conversion of the returned panels.

Raw-count LSI applies TF-IDF lazily and reports Pearson correlations with
total column counts, leaving constant-depth results undefined. Components
are never discarded by depth. Normalized MEX supports factorization
without refitting the supplied normalization.

Run `scripts/verify_science.py --binary PATH --matrix COUNTS --signac-source R_FILE`
with the original atac_small peaks assay and Signac preprocessing.R.
On 323 features by 100 barcodes with 4,269 stored counts, the largest
absolute error across the four R profiles was 3.56e-15 or less. Three
rank-four LSI comparisons against NumPy had relative singular value
errors below 1.3e-15 and projector errors below 1.1e-10. Labels and
intervals in this numerical check were synthetic. This verifies the
algebra on the tested counts, independent of biological interpretation.

The [clustered-spectrum regression](../scripts/check_lsi_cluster.py) uses
a 960 by 576 sparse matrix with 5,640 entries and four nearly equal
leading singular values. For two seeds with block width 12, maximum
relative singular error was 2.44e-15, subspace error 9.13e-14 and
two-sided residual 4.85e-14. The held-out projection test uses reversed
peak order and two queries with different depths from the ten reference
cells. The largest component Gram error was 1.51e-14 with frozen Signac-1
weights. Refitting IDF on the query gave an error of 7.86. Comparing Gram
matrices avoids attributing a difference to arbitrary component signs.

## Pseudobulk and differential accessibility

Pseudobulk sums exact integer counts by `sample_id` and optional metadata
strata. Every group records its sample and cell count. Differential analysis
requires one pseudobulk column per independent biological sample in one
stratum and at least two samples in each of two groups by default.

In permutation mode each feature is transformed per sample as `log2(1 + 1e6 * count / depth)`.
Depth is the sum of the supplied tested counts in that sample. The effect is
the difference of group means on this scale. The two-sided p-value compares
the absolute effect with those from label permutations. Enumerate all
labelings when their number fits within the budget. Otherwise use seeded
uniform draws and the plus-one correction. Adjust across tested features
with Benjamini–Hochberg.

The null assumes exchangeable independent samples. Total-count scaling is
compositional, and a zero-depth sample is an error. The alternate
[negative binomial model](DIFFERENTIAL.md) supports paired donors,
batch terms, quantitative covariates and regularized dispersion estimates. [Permutation p-values](https://pubmed.ncbi.nlm.nih.gov/21044043/),
[Benjamini–Hochberg procedure](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

## Fixed-bin peaks and consensus

The native caller uses Tn5-adjusted fragment endpoints and a uniform
genome-wide background proportional to each bin's actual width. It calculates
conservative one-sided conditional binomial bounds for each endpoint class
and combines them with Bonferroni correction. BH covers all fixed bins
including empty and below-threshold bins. Output records are significant
occupied bins with count, p-value and q-value. Local background,
mappability, sequence bias and summits are outside the fixed-bin model.
The [local method](PEAKS.md) includes multiscale backgrounds, excluded
bases and summits. See [peak validation](PEAK_VALIDATION.md) for the
comparison with MACS3, Cell Ranger and split barcode sets.

Consensus sweeps BED intervals from distinct biological samples. At a base
each sample contributes at most one vote, even if its peaks overlap or
repeat. Returned spans retain constant supporting sample membership.

## Motif overrepresentation

The input is a peak universe, its selected subset and a sparse table of
already assigned peak-motif occurrences. Each distinct motif is one
hypothesis. Calculate the upper hypergeometric tail for its observed
selected-peak overlap and apply BH over all supplied motifs, including
motifs absent from the selected set. The method assumes exchangeability
of peaks under the null. The supplied universe determines what was callable.
For a conditional null, [matched permutations](MOTIFS.md) preserve
the number selected within strata of GC, width, baseline accessibility,
mappability and promoter status. Inspect the balance report before
interpreting the empirical p-values.
