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
IDs, coordinates, the profile and scale. Projection matches complete feature
identities and rejects an observed Signac feature with undefined fitted IDF.
Normalized output uses real-valued Matrix Market in a separate directory.
[Signac 1.17.1 source](https://github.com/stuart-lab/signac/blob/1.17.1/R/preprocessing.R)

## LSI

The uncentered matrix is represented as CSC. A seeded orthogonal block
iteration uses sparse multiplies by the matrix and its transpose. It solves a
small projected symmetric problem, reports residuals and canonicalizes signs.
Embeddings are right singular vectors scaled by the singular values.
Feature loadings are left singular vectors. Components with close or equal
singular values should be compared by subspace. No depth-based component is
automatically excluded. The numerical workspace limit excludes the input
CSC matrix.

## Pseudobulk and differential accessibility

Pseudobulk sums exact integer counts by `sample_id` and optional metadata
strata. Every group records its sample and cell count. Differential analysis
requires one pseudobulk column per independent biological sample in one
stratum and at least two samples in each of two groups by default.

Each feature is transformed per sample as `log2(1 + 1e6 * count / depth)`.
Depth is the sum of the supplied tested counts in that sample. The effect is
the difference of group means on this scale. The two-sided p-value compares
the absolute effect with those from label permutations. Enumerate all
labelings when their number fits within the budget. Otherwise use seeded
uniform draws and the plus-one correction. Adjust across tested features
with Benjamini–Hochberg.

The null assumes exchangeable independent samples. Total-count scaling is
compositional, and a zero-depth sample is an error. The model has no batch
design, pairing, dispersion estimation or covariates. It has synthetic
exact-enumeration validation. [Permutation p-values](https://pubmed.ncbi.nlm.nih.gov/21044043/),
[Benjamini–Hochberg procedure](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

## Fixed-bin peaks and consensus

The native caller uses Tn5-adjusted fragment endpoints and a uniform
genome-wide background proportional to each bin's actual width. It calculates
conservative one-sided conditional binomial bounds for each endpoint class
and combines them with Bonferroni correction. BH covers all fixed bins
including empty and below-threshold bins. Output records are significant
occupied bins with count, p-value and q-value. Local background,
mappability, sequence bias and summits are outside this model.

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
Length, mappability, GC content and baseline accessibility are outside this
model.
