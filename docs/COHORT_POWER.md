# Paired two-sided power after cohort calibration

At eight pairs, [cohort calibration](COHORT_CALIBRATION.md) reduced
clean complete-null discoveries from 33 to 4 cohorts out of 320.
It retained all guarded discoveries on the 96-effect panel. The cost
is visible with only 12 effects, especially at four pairs. These are
simulations at a common nominal 5% threshold. The methods have different
realized false discovery rates.

## Reproduce

Use the project CLI and the Python environment for the
[moderated power benchmark](MODERATED_POWER.md) with NumPy and SciPy.

~~~sh
python3 -B scripts/check_cohort_calibration.py target/debug/kira-atac \
  --both-densities --workers 4
python3 -B scripts/check_cohort_calibration.py target/debug/kira-atac \
  --small-panel --sparse-effects --training 500 --mixed 512 --null 512 --workers 4
python3 -B scripts/check_sparse_moderation.py target/debug/kira-atac
~~~

The first two commands simulate paired negative-binomial counts with
variable exposure, donor effects and heterogeneous dispersion. A mixed
panel has 96 or 12 nonzero log2 fold changes out of 192 peaks, half
at +1.25 and half at -1.25. Spiked panels have one measurement replaced
by 12 times its count plus 12 at each of 16 randomly chosen null peaks.
Both clean and spiked reference banks are always used. Filtering requires
nonzero counts in at least four samples. See also the
[original 160-peak regression](POWER_PAIRED_NB.md).

The simulator keys the generator by pair count, scenario and replicate.
The first run starts at 62000 for references, 64000 for null and dense
targets and 66000 for sparse targets. The second adds 10000 to each
start. The script checks for duplicate inputs, tests the CLI family,
reconstructs unguarded moderated QL tails from fitted F statistics and
degrees of freedom using SciPy, checks donor masking and recomputes BH,
inclusive cohort ranks and final adjusted values. The tail calculation
uses Kira's fitted model. It does not independently refit dispersion.

## Main panel

Each cell reports **mean false discovery proportion / power**, both in
percent. For zero effects only the percentage of cohorts with any call
is defined. A cohort with no calls contributes zero false discovery
proportion. Power includes all simulated effects, including filtered
peaks. QL denotes moderated QL before guarding. Guard and gate are
successive steps on the same targets.

For each pair count and spike condition there were 300 control cohorts,
320 complete-null targets and 128 targets per effect density. In total
5,256 distinct cohorts yielded 660,303 retained target hypotheses.

| Pairs | Spikes | Effects | QL | Guard | Guard + gate |
| ---: | :--- | ---: | ---: | ---: | ---: |
| 4 | no | 0 | 10.94 | 10.00 | 2.50 |
| 4 | no | 96 | 2.95 / 7.14 | 2.72 / 6.53 | 2.72 / 6.53 |
| 4 | yes | 0 | 17.50 | 11.25 | 1.56 |
| 4 | yes | 96 | 9.26 / 2.11 | 4.08 / 1.46 | 4.08 / 1.46 |
| 4 | no | 12 | 10.62 / 1.37 | 9.06 / 1.24 | 5.16 / 0.85 |
| 4 | yes | 12 | 14.52 / 0.98 | 8.85 / 0.78 | 3.52 / 0.13 |
| 8 | no | 0 | 10.31 | 10.31 | 1.25 |
| 8 | no | 96 | 1.75 / 41.59 | 1.69 / 41.28 | 1.69 / 41.28 |
| 8 | yes | 0 | 8.75 | 6.88 | 1.25 |
| 8 | yes | 96 | 2.83 / 35.36 | 2.12 / 34.95 | 2.12 / 34.95 |
| 8 | no | 12 | 4.64 / 11.00 | 4.32 / 10.68 | 2.89 / 8.72 |
| 8 | yes | 12 | 6.59 / 6.90 | 4.61 / 6.71 | 3.44 / 5.27 |
| 16 | no | 0 | 5.62 | 5.62 | 4.06 |
| 16 | no | 96 | 1.61 / 80.18 | 1.61 / 80.17 | 1.61 / 80.17 |
| 16 | yes | 0 | 5.31 | 5.00 | 2.19 |
| 16 | yes | 96 | 2.11 / 78.61 | 1.95 / 78.58 | 1.95 / 78.58 |
| 16 | no | 12 | 1.34 / 55.08 | 1.34 / 55.08 | 1.34 / 55.08 |
| 16 | yes | 12 | 2.83 / 52.41 | 2.52 / 52.41 | 2.52 / 52.41 |

For the clean gated null, exact pointwise 95% binomial intervals are
1.09% to 4.87% at four pairs, 0.34% to 3.17% at eight and 2.18% to
6.85% at sixteen. With four pairs and 12 effects, the clean mean false
discovery proportion reached 5.16% (bootstrap interval 1.95% to 9.06%).

The first command also runs fixed-input regressions. Each null panel must
have at most 16 cohorts with a false call. The gate must retain all
guarded true discoveries on each 96-effect panel. Clean gated true
discovery counts must reach 780 and 5,000 for the dense four- and
eight-pair panels and 125 for the sparse eight-pair panel. These checks
were chosen after measuring this fixture. They detect software changes
and do not provide an independent validation of the method.

## Repeat with new controls and sparse targets

The follow-up used 500 new controls per bank and 512 new targets per
scenario. It covered 6,096 distinct cohorts and 780,774 retained target
hypotheses. The analysis used the same gate and decision threshold.

| Pairs | Spikes | Effects | QL | Guard | Guard + gate |
| ---: | :--- | ---: | ---: | ---: | ---: |
| 4 | no | 0 | 12.70 | 11.13 | 3.52 |
| 4 | no | 12 | 10.64 / 2.21 | 7.95 / 1.94 | 4.82 / 1.14 |
| 4 | yes | 0 | 15.23 | 8.40 | 1.37 |
| 4 | yes | 12 | 14.65 / 0.80 | 8.17 / 0.47 | 2.83 / 0.15 |
| 8 | no | 0 | 9.77 | 9.38 | 1.95 |
| 8 | no | 12 | 4.51 / 11.07 | 4.46 / 11.05 | 4.11 / 9.81 |
| 8 | yes | 0 | 8.20 | 7.23 | 1.95 |
| 8 | yes | 12 | 5.20 / 7.45 | 4.42 / 7.29 | 3.60 / 5.58 |

At four pairs, the clean mixed mean false discovery proportion was 4.82%
(3.27% to 6.53%). At eight pairs it was 4.11% (2.90% to 5.42%).
Compared with guarding alone, the clean power loss was 0.80 percentage
points at four pairs and 1.24 at eight. The corresponding paired 95%
bootstrap intervals for the loss were 0.57 to 1.06 and 0.86 to 1.64
percentage points. With four pairs and spikes, gated power was only
0.15%. A negative result in this setting provides little evidence of
absence.

The percentile intervals use 10,000 draws of target cohorts with
replacement. All intervals condition on the fitted reference banks and
are pointwise across scenarios. The exact binomial interval in the JSON
describes the probability of at least one false call. For mixed panels
the separate `gated_fdp` interval describes mean false discovery
proportion. Neither experiment establishes uniform 5% FDR control for
mixtures of null and changing peaks, nor superiority at matched empirical
FDR. In particular, simulated controls cannot establish exchangeability
with a biological study.
