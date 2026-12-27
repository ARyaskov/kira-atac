# Calibrated local peak backgrounds

Use `call-peaks --method local --background-rho RHO` to allow excess
conditional variation in an independent endpoint class. The existing
binomial bound remains the default at zero. A positive value in
`(0, 1)` specifies the correlation of Bernoulli trials under a beta-binomial
model, with the same exposure fraction `p` in each neighborhood.
Given the total endpoint count `n`, the model has mean `n p` and
variance `n p (1 - p) (1 + (n - 1) rho)`. The tail uses the beta shape
parameters `p (1-rho)/rho` and `(1-p) (1-rho)/rho`.

For each radius and endpoint class, the reported bound is the larger of
the beta-binomial upper tail and the existing binomial Chernoff bound.
The radius, endpoint and BY rules retain their definitions. For more than
65,536 trials, replace direct summation with an upper bound from the
falling factorial moments. For observed count k and order r from 1 to
min(k, 4096), apply Markov's inequality to X falling r divided by k
falling r. Given a beta rate U, the conditional expectation of the
numerator is n falling r times U to the power r. Integrating over U
gives successive factors (n-i)/(k-i) times (alpha+i)/(alpha+beta+i)
for i from 0 to r-1. Both ratios are nondecreasing. Stop when the
next factor reaches one. This upper bound can sacrifice sensitivity,
but permits enrichment at high depth. Cache and grouped TSV paths use
the same probability calculation. The bounds treat rho as fixed and
do not account for uncertainty in an estimated correlation.

## Control calibration

Create tab-separated tables of nonoverlapping control neighborhoods
with these columns.

~~~text
contig  start  end  trials  central_count  exposure_fraction
~~~

Coordinates describe the entire neighborhood, including the tested bin.
For one endpoint class, `trials` counts endpoints from the full
neighborhood and `central_count` counts the subset in the bin.
At high depth the calibration script evaluates the same upper bound
independently with cumulative log moments, using up to 4096 orders
and restricting input to exactly representable integers below 2^53.
`exposure_fraction` is its fraction of callable exposure. The two
tables must use disjoint contigs and the same chemistry, masking,
exposure definition, endpoint class and window geometry. Independent
null controls and a prospective analysis specification are necessary
for transfer to samples under test.

~~~sh
python scripts/calibrate_peak_background.py train.tsv holdout.tsv
~~~

The method of moments computes the sum of squared residuals minus
binomial variance, divided by the sum of `n (n-1) p (1-p)`. Negative
estimates map to zero. The holdout evaluates nominal and corrected
tails without refitting. A single CLI value is used across scales and
endpoint classes. Compare control diagnostics across all intended radii
and endpoints before use. An estimated correlation can address some
extra variation. Errors in exposure means and changes in chemistry can
still invalidate p-values. A higher tail probability can reduce power.

## Validation

~~~sh
python scripts/check_peak_overdispersion.py target/debug/kira-atac
~~~

The CLI probabilities agreed with direct SciPy mass summation at
correlations 0.001, 0.05, 0.3 and 0.9. A simulated beta-binomial null
with true rho 0.05 gave a fitted 0.04917 on 5,000 training windows.
Among 5,000 independent holdout null windows, the nominal and adjusted
tests reported 608 and 44 hits at unadjusted p <= 0.01. In 5,000
alternative windows with mean probability 0.5 versus a null mean of 0.2,
the corresponding sensitivity was 92.14% and 57.12%. The nominal result
comes with substantially higher false positives in this simulation.

For a real-data diagnostic, use the full-depth 10x 500 PBMC v1.1
fragment table, producer labels and peaks. The helper generates
500-base centers with two 5,000-base flanks from non-overlapping
neighborhoods entirely outside published peaks. It uses left endpoints
of producer-negative barcodes, a proxy population that can contain
low-quality cells. Odd autosomes are used for fitting. Even autosomes
are used once for evaluation.

~~~sh
python scripts/make_peak_control_windows.py fragments.tsv.gz peaks.bed singlecell.csv \
  hg38.chrom.sizes train.tsv holdout.tsv
python scripts/calibrate_peak_background.py train.tsv holdout.tsv
~~~

The training set contained 81,294 neighborhoods and gave rho 0.03797.
In the 82,259 holdout neighborhoods, the number of p-values <= 0.001
fell from 61 to 33. At 0.05 the count stayed 1,851. This exercise covers
one radius and one endpoint with an endogenous proxy for the null.
It does not establish calibration at the genome-wide discovery threshold.
The fit is specific to this library and setting.

References

- [SciPy beta-binomial distribution](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.betabinom.html)
- [Prediction intervals for overdispersed binomial endpoints](https://doi.org/10.1002/pst.70033)
- [10x PBMC v1.1 dataset](https://www.10xgenomics.com/datasets/500-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-next-gem-v-1-1-1-1-standard-2-0-0)

The public deep-window regression compares 60,000 successes out of
90,000 per endpoint with exposure 0.2 and rho 0.05. After correcting
for the two endpoint classes, direct SciPy summation gives 0.00002367.
The CLI bound is 0.00017394. The bin now passes the BY criterion at
0.05. The previous depth cap returned one.
