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

## Simultaneous bounds from control windows

Use `--background-rho-bounds bounds.tsv` when the correlation
comes from calibration data. The file records the joint calibration
error and the tested bin size. It supplies one upper bound for each
endpoint at every tested radius. Set the CLI radii and bin size to
match. The fixed-rho flag is incompatible with a bounds file.

```text
calibration_error	0.01
bin_size	500
radius	left_rho_upper	right_rho_upper
5000	0.12	0.12
20000	0.17	0.17
```

The example values illustrate the schema. Use bounds from independently
prepared null controls with matching protocol, genome, bin size, masks,
exposure and depth. Prespecify the tested radii and endpoint classes.
For each calibration library and stratum, use disjoint windows. Separate
training and evaluation inputs before scoring. The extractor uses odd
autosomes for training and even autosomes for evaluation. Supplying both
endpoint classes and multiple radii generates named panel directories in
one pass. The extractor reads gzip data from standard input when the
fragment path is `-`.

```sh
python3 scripts/make_peak_control_windows.py fragments.tsv.gz peaks.bed singlecell.csv \
  hg38.chrom.sizes train holdout --radius 5000 --radius 20000 --endpoint both
python3 scripts/calibrate_peak_background.py --calibration-error 0.01 --out-bounds bounds.tsv \
  --stratum library 5000 left train/5000-left.tsv holdout/5000-left.tsv \
  --stratum library 5000 right train/5000-right.tsv holdout/5000-right.tsv \
  --stratum library 20000 left train/20000-left.tsv holdout/20000-left.tsv \
  --stratum library 20000 right train/20000-right.tsv holdout/20000-right.tsv
kira-atac call-peaks --input sample.katac --sizes hg38.chrom.sizes --method local \
  --background-radius 5000,20000 --background-rho-bounds bounds.tsv --max-q 0.05 \
  --out peaks.bed
```

Additional training libraries require the same radius and endpoint
combinations. Each stratum estimates its upper bound separately. The
published value for each radius and endpoint is the maximum of the
corresponding library bounds. The holdout summary reports both the
fixed-rho and shared-bound results. A library identifier identifies the
training source. An evaluation panel may come from a different donor
when the intent is to measure transfer.

For a window of depth `n >= 2` and central count `X`, let
`W = 2 X (n-X) / (n(n-1))`. This is the fraction of discordant ordered
pairs. Its expected value under the beta-binomial model is
`2 p (1-p) (1-rho)`. Conditional on the depths and prespecified
exposures, apply the one-sided empirical Bernstein inequality to
`1-W` across independent training windows. This gives a lower
confidence bound on the sum of the expected discordance values and
therefore an upper confidence bound on rho. The inequality permits
windows with different depths and exposures. Divide the joint
miscoverage budget among all library, radius and endpoint combinations
by a union bound. The simultaneous coverage calculation allows
dependence between different strata. It requires independent
training windows within each stratum. Windows with fewer than two
cuts contribute no information about rho. The variance bound uses
[Maurer and Pontil, Theorem 11](https://arxiv.org/abs/0907.3740).

For each tested bin, the factorial moment bound is monotone in the rho
upper endpoint. The rate factor at order `i` is
`(p (1-rho) + i rho) / (1-rho + i rho)`. Its derivative in rho is
nonnegative. The minimum of the valid moment bounds therefore
dominates the beta-binomial tail over the full interval from zero to the
supplied upper bound. Use this envelope across all window depths. The
exact beta-binomial tail at the upper endpoint alone lacks that
monotonicity. The binomial Chernoff bound remains a conservative floor
for the reported value.

For calibration error `delta`, the CLI reports
`delta + (1-delta) * q_BY` in the usual q-value field and compares
it with `--max-q`. Under the model, independent calibration and
simultaneous coverage make BY valid conditionally on the training
data when the bounds cover. The false discovery proportion is at most
one in the remaining event, which accounts for the added error term.
Overlapping candidate windows and dependence between endpoints are
handled by the existing radius, endpoint and BY rules. Errors in the
exposure model, dependence among calibration windows within a stratum,
and transfer to unrepresented samples can invalidate the coverage
argument. Assess these assumptions on controls from the intended assay.

## Validation of the uncertainty bounds

The CLI oracle calibrates eight synthetic strata from 160,000 training
windows and tests 40,000 held-out null windows. It checks the
factorial envelope against SciPy beta-binomial tails over a grid of
correlations below each fitted bound. The grouped fragment call matches
an independent calculation of both the raw p-value
(`5.059122678e-8`) and the adjusted q-value (`0.01000146698`).
The Rust regression also checks indexed-cache equivalence and refuses
missing or malformed radius bounds and an invalid error budget.

| At raw p <= 0.01 | Binomial | Fixed rho | Simultaneous bound |
| --- | ---: | ---: | ---: |
| Null hits out of 40,000 | 4,298 | 334 | 18 |
| Sensitivity on 5,000 strong alternatives | 99.34% | 91.98% | 73.12% |

These values describe the simulated data. Keeping a simultaneous
confidence bound can substantially reduce sensitivity.

The 10x PBMC v1.1 diagnostic used all four radius and endpoint strata.
The mask came from the producer peaks. The candidate null windows
contained only fragment ends from barcodes outside the producer
cell list. The samples are an empirical background proxy.

| Radius | End | Training | Holdout | Rho upper | Binomial / fixed / bounded hits at raw p <= 0.01 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 5000 | Left | 81,294 | 82,259 | 0.11990 | 208 / 203 / 129 |
| 5000 | Right | 81,342 | 82,252 | 0.11620 | 226 / 224 / 144 |
| 20000 | Left | 18,819 | 19,951 | 0.16593 | 50 / 33 / 2 |
| 20000 | Right | 18,818 | 19,948 | 0.16062 | 53 / 34 / 3 |

The real window diagnostics use aggregate hit counts at raw thresholds.
They do not establish FDR for peak calling in known cells.

### Transfer across held-out donors

The two GSE178428 libraries from [GSM5390933](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5390933)
and [GSM5390934](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5390934)
use bead-based ATAC-seq. This protocol differs from the 10x v1.1
library above. Both complete GEO fragment streams were used.
The extractor uses `--geo-donor Donor1` or `--geo-donor Donor2` and
interprets the label input as the study cell metadata. It excludes
annotated cells for that library and masks published study peaks.
Supply hg19 sizes and inputs from the [GEO donor comparison](GEO_DONOR_PEAKS.md).
Use odd autosomes for calibration in one donor and even autosomes for
evaluation in the other, then reverse the roles.

```sh
for donor in 1 2; do
  python3 scripts/make_peak_control_windows.py "donor$donor.fragments.tsv.gz" \
    study-peaks.bed.gz study-cells.gz hg19.chrom.sizes "fit-$donor" "eval-$donor" \
    --radius 5000 --radius 20000 --endpoint both --geo-donor "Donor$donor"
done
for donor in 1 2; do
  other=$((3 - donor))
  args=()
  for radius in 5000 20000; do
    for endpoint in left right; do
      panel="$radius-$endpoint.tsv"
      args+=(--stratum "donor$donor" "$radius" "$endpoint" "fit-$donor/$panel" "eval-$other/$panel")
    done
  done
  python3 scripts/calibrate_peak_background.py --calibration-error 0.01 \
    --out-bounds "donor$donor.bounds.tsv" "${args[@]}"
done
```

| Training donor | Holdout donor | Window-stratum observations | Binomial / fixed / bounded at raw p <= 0.01 | Binomial / fixed / bounded at raw p <= 0.001 |
| --- | --- | ---: | ---: | ---: |
| GSM5390933 | GSM5390934 | 178,308 | 524 / 497 / 205 | 112 / 47 / 2 |
| GSM5390934 | GSM5390933 | 160,697 | 357 / 356 / 186 | 76 / 31 / 2 |

Window-stratum observations sum the separately counted windows for the
two radii and two endpoint classes. The observations can overlap across
strata. The upper bounds ranged from 0.10389 to 0.17853 from the first
donor and 0.07553 to 0.18124 from the second. Each donor had distinct
biological material. The use of producer-negative barcodes and a shared
study mask makes these an empirical background proxy. No calibrated
bounds were transferred between bead-based ATAC and 10x libraries.

### Discovery cost on an annotated cell population

A separate public CLI check used all 9,091,628 autosomal fragments
assigned to the 484 producer-called 10x v1.1 barcodes. It streamed
the same adjusted fragments to three local calls with 500-base bins,
both 5,000- and 20,000-base flanks, no masking or exposure weights and
q <= 0.05. The default binomial mode returned 75,354 tested bins.
A fixed rho of 0.06 returned 3,977. The simultaneous 10x proxy
bounds from the table above returned zero.

To reproduce the comparison, select the four-column interval and
barcode keys from the original file by the producer's
`is__cell_barcode` column. Retain the original support field
and restrict the fragments and genome sizes to autosomes. Use
the same filtered input for each invocation.

```sh
kira-atac call-peaks --method local --adjusted-fragments --input selected.tsv.gz \
  --sizes autosomes.sizes --peak-boundaries tested --bin-size 500 \
  --background-radius 5000,20000 --max-q 0.05 --out nominal.bed
kira-atac call-peaks --method local --adjusted-fragments --input selected.tsv.gz \
  --sizes autosomes.sizes --peak-boundaries tested --bin-size 500 \
  --background-radius 5000,20000 --max-q 0.05 --out fixed.bed --background-rho 0.06
kira-atac call-peaks --method local --adjusted-fragments --input selected.tsv.gz \
  --sizes autosomes.sizes --peak-boundaries tested --bin-size 500 \
  --background-radius 5000,20000 --max-q 0.05 --out bounded.bed --background-rho-bounds bounds.tsv
```

Under the beta-binomial model and simultaneous coverage, the raw
envelope dominates the true upper-tail probability at each radius
and endpoint. This is a property of the moment bound. Empirical
bound hits were below the nominal fractions in the twelve observed
real holdout strata at the reported thresholds. These diagnostics
cannot establish the assumptions for a new target, especially
when calibration uses a population of different barcode quality.
The zero whole-genome result demonstrates that these bounds are
too conservative for discovering peaks in this library at the
specified q threshold. The reference call counts do not supply
ground truth for the missed discoveries.
