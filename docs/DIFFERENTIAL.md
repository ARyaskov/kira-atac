# Differential accessibility

Aggregate raw ATAC counts by biological sample and a cell population with
`pseudobulk --group-by cell_type`. Use `--stratum cell_type=B_cell` on
`differential` for a B cell comparison. Repeat the flag to select several
grouping fields, such as cell type and tissue. Each comparison must contain
a single value for every remaining grouping field. A grouping field that
also defines a sample-level design term must agree with sample metadata.

Use a unique `sample_id` for each biological sample. If sample metadata has
a `donor_id` column, the command checks it for repeated biological units.
Use `--donor-column` to specify a different column. If donor metadata is
absent, each sample is assumed to be an independent donor. Supply donor
metadata when multiple samples came from the same individual. Aggregate
technical replicates upstream.

## Permutation test

This is the default. The statistic is the treated-minus-control mean of
log2(1 + CPM), with sample exposures resolved as described below.
The test assumes exchangeable biological samples. If `batch` is present in
sample metadata, the permutation test requires the samples to share a batch.
It prints the lower bound on attainable p-values. For 2 treated and 2 control
samples the exact two-sided floor is 1/3. The plus-one floor for 9,999 simulated
draws is 1/10,000.

To apply condition-independent filtering, specify `--min-total-count` and
`--min-nonzero-samples`. These thresholds use only the selected population.
Feature filtering leaves the library totals unchanged. BH adjustment covers
the retained hypotheses. Use --permutation-threads to compute disjoint
ranges of retained features concurrently. The same seeded or exact label
sequence is sent in bounded blocks to all workers, and the output is
independent of the worker count.

## Library normalization

Both models use total peak counts by default. Supply positive external
exposures with --exposure-column FIELD, such as independently measured
library sizes or factors derived from spike-ins. The permutation transform
uses one million divided by the sample exposure. NB uses the log exposure
as its offset.

The --normalization flag also accepts tmm and median-ratio. TMM estimates a
weighted log fold change over shared positive peaks, trims 30 percent from
each tail of the log-ratio ranks and 5 percent from each tail of the
average abundance ranks, and centers the factors to geometric mean one.
The reference is the sample whose relative upper quartile is closest to
the mean upper quartile. For sparse quartiles it is the sample with the
largest sum of square roots of counts. A sample with no shared peaks after
trimming produces an error. The median-ratio convention takes the nth root
of the product of positive counts for n samples, skips zero counts when
forming ratios and computes medians on the log scale. Median-ratio
exposures have the same geometric mean as the original library totals.
These settings retain relative units. They do not recover absolute global
changes without assumptions about a stable reference.

Optional --normalization-features PATH supplies one predeclared stable
peak ID per line for estimating totals or factors. The tested features
are controlled separately by the analysis filters. Specify external
exposures or a count-based normalization method, and record the chosen
exposure and method with --design-out.

## Export for external analysis

Use `--design-out design.tsv --counts-out raw-pseudobulk` to export selected
sample columns in their analysis order. The design uses pseudobulk group IDs
as its first column. In the raw MEX bundle, `barcodes.tsv.gz` gives those same
IDs in column order. All original features are exported so external analysis
can reproduce library totals or apply its own thresholds. Read the
`treated` column as a binary design term, `donor_id` and `batch` as factors
where applicable, and `exposure` as the library size for the log offset.

## Negative binomial model

Choose `--method negative-binomial` for a log-link NB2 generalized linear
model on original counts. For a paired study, add `--paired` and supply
exactly one sample in each condition for each donor. The model includes
a categorical donor term in paired studies. It includes a categorical
`batch` term if supplied, and accepts a different batch column with
`--batch-column`. Each `--covariate FIELD` adds a numeric additive term.
Confounded and saturated designs are rejected.

The model uses the log of the library total as an offset. With
`--exposure-column FIELD`, it uses the supplied positive exposure instead.
Library size normalization estimates changes in relative accessibility.
Report how the exposure was chosen when using an alternative offset.

The NB2 variance is mu + dispersion * mu^2. The default Pearson
estimator fits the full Poisson design and divides its excess Pearson
statistic by sum((1 - leverage_i) * mu_i). The weights account for
unequal depth and the design. As an alternative, --nb-dispersion cox-reid
maximizes the adjusted profile likelihood for each feature, with dispersion
constrained to [1e-6, 100]. This costs several fits per feature. Both
estimators use an abundance trend interpolated from log-scale bin medians.
For LRT, feature dispersions shrink towards this trend with ten prior
degrees of freedom. Supply a fixed dispersion of at least 1e-6 through
--dispersion for comparison to an external implementation.

When using fixed dispersion, the default NB test is LRT with one
chi-square degree of freedom. When estimating dispersion, the default is
a quasi-likelihood F test with the trend as the NB baseline. Choose
either through --nb-test. The F statistic divides the nested-model
deviance difference by max(1, (full deviance + 10) / (residual df + 10)).
Its denominator degrees of freedom are residual df + 10. This simple
moderation towards unit residual dispersion uses a predeclared prior.
It differs from edgeR's fitted quasi-dispersion prior and small-count
degrees-of-freedom adjustments. Treat the estimated-dispersion and QL
paths as experimental until validated on representative assays. Fixed
dispersion with the LRT retains the previous statistic and p-value.

The output includes the test name, statistic and, for QL, the moderated
dispersion factor and denominator degrees of freedom. All-zero features
are filtered automatically. A feature with an entire condition at zero
has no finite log-link condition coefficient. It is reported as
boundary-all-zero-condition, with unavailable statistics. Boundary and
other nonconvergent fits still consume hypotheses in BH. The command
fails when no estimates or fits are available.

Example for a paired B cell study with two batches and a numeric covariate.

```sh
kira-atac differential \
  --input pseudobulk --metadata samples.tsv \
  --contrast condition,treated,control --stratum cell_type=B_cell \
  --method negative-binomial --paired --batch-column batch --covariate processing_hours \
  --min-total-count 30 --min-nonzero-samples 3 \
  --design-out design.tsv --counts-out raw-pseudobulk --out differential.tsv
```

The fixed-dispersion regression fixture compares the public CLI with
[R MASS negative.binomial](https://stat.ethz.ch/R-manual/R-devel/library/MASS/html/negative.binomial.html).
It includes a positive effect, a feature whose count is proportional to
exposure, a rank-deficient control and a sparse feature excluded before BH.
The chi-square approximation can be inaccurate with small sample sizes or
very sparse features. The dispersion moderation is a specific exploratory
model and requires simulation and cohort-level validation before claims
about empirical FDR or power.

Run the live reference check with R and its MASS package installed.

```sh
python3 scripts/check_differential.py target/debug/kira-atac
```

With R 4.6.2 and MASS 7.3-66, the paired fixture gave an absolute
difference of about 1.5e-9 in the log2 rate ratio and 2.9e-13 in the
p-value. With the previous dispersion formula, a seeded 24-sample simulation with 200 null peaks and 200
two-fold effects ran with estimated dispersion. Thirteen null peaks
had nominal p below 0.05. At BH q below 0.05, nine null peaks and 199
effect peaks were called. All 400 fits converged. These are observations
from one synthetic cohort. They provide a regression control and require
independent replication for broader calibration claims.
