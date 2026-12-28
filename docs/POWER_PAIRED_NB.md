# Statistical power for sparse paired ATAC counts

The paired NB2 model estimates one intercept per donor and a shared
condition effect. A donor with two zero counts has a likelihood optimum
as its intercept tends to negative infinity. Both observations then have
zero fitted means and zero deviance. Keeping that pair in a finite
optimization made the Fisher information singular and could prevent an
otherwise estimable contrast from being tested.

The fit profiles those donor intercepts out of both models for each
peak. The remaining rows still include single zero counts in informative
pairs. The fitter recomputes the nuisance basis and confirms that the
treatment column adds rank. A contrast that loses rank has status
`nonestimable-contrast`. The same restricted design is used to estimate
feature dispersion and to compute the effective residual degrees of
freedom. The original label-independent peak family still determines BH.
An unavailable p-value occupies its original family position as 1 for
the correction and appears as NA in the result.

[Degrees of freedom with zero fitted counts](https://pubmed.ncbi.nlm.nih.gov/28599403/)

## Regression fixture

For a paired peak with counts `(0, 0), (0, 5), (2, 18), (5, 23)`,
the first pair contributes zero at the profile optimum. The independent
R MASS calculation uses the remaining six counts, one intercept per
remaining donor, their original offsets, and fixed NB2 dispersion 0.1.
The likelihood ratio is 16.78658122070328. The QL F tail with 12
denominator degrees of freedom gives 0.001541425150383802. An unavailable
boundary peak and a high-p control keep the BH denominator at three.
The CLI regression also aliases a numeric covariate with the treatment
after removing the zero pair and checks the nonestimable status.

## Held-out simulation

Run `scripts/check_power_paired_nb.py` against the current executable
and a baseline built from `bd1e114`, using an environment with NumPy,
Rscript, edgeR and DESeq2.

```sh
python3 -B scripts/check_power_paired_nb.py target/debug/kira-atac --baseline /path/to/baseline
```

The simulation uses eight matched donors and 160 peaks per cohort.
It samples from an NB2 distribution with varying abundance and
dispersion, an exposure offset, and a donor-by-peak random intercept
shared by the two observations. It compares eight global-null cohorts and
eight mixed cohorts where one in four peaks has a true twofold effect.
The seeds differ from those in the earlier reference benchmark.

A minimum of four nonzero samples defines the tested family for every
method. Power uses every simulated effect in the denominator, including
effects removed by that rule. The script recomputes whole-family BH
and independently checks the denominator degrees of freedom for all
available current KIRA p-values. The external tools estimate dispersions
and use their own tests on the same named counts and offsets.

| Method | Unavailable global-null peaks / 1,280 | Global-null rate at p ≤ 0.05 | Unavailable mixed peaks / 1,280 | Power at BH q ≤ 0.05 | False mixed discoveries |
| --- | ---: | ---: | ---: | ---: | ---: |
| KIRA before correction | 311 | 3.20% | 243 | 54 / 320 (16.88%) | 0 |
| KIRA after correction | 1 | 4.14% | 0 | 58 / 320 (18.13%) | 0 |
| edgeR 5.0.1 QL | 0 | 4.30% | 0 | 111 / 320 (34.69%) | 1 |
| DESeq2 1.54.2 LRT | 0 | 2.19% | 0 | 80 / 320 (25.00%) | 0 |

R 4.6.2 ran both executable references. All four methods returned zero
discoveries at BH q ≤ 0.05 in the eight global-null cohorts. The current
paired model recovered 553 formerly unavailable tests across the two
panels. The remaining missing p-value came from an all-zero condition.
The recovery improved observed power modestly. The external methods
still detected more true effects under this design. This sample of
cohorts leaves the true false discovery rate uncertain.

## Two-sided moderation on the same sparse seeds

~~~sh
python3 -B scripts/check_sparse_moderation.py target/debug/kira-atac
~~~

This regression reuses the sixteen cohorts above. The original QL
mode detected 58 of 320 effects. Both [moderated QL](MODERATED_QL.md)
and its [donor guard](DONOR_GUARD_VALIDATION.md) detected 104 of 320
(32.50%). All three modes made zero false discoveries in these cohorts.
One null test was unavailable per mode. The check recomputes BH and
requires at least 100 true discoveries in each moderated run across
the eight mixed cohorts. This regression threshold tracks a known
dataset. For a separate experiment with both signs and measurement
spikes see the [larger panel](MODERATED_POWER.md).

## Cohort calibration regression

The same script now also fits a [null reference](COHORT_CALIBRATION.md)
using 300 independent simulated eight-pair cohorts, seeds 81000 through
81299. The original 16 evaluation cohorts are disjoint. Donor labels
are scoped to their simulated cohort. The test checks that the guarded
and gated raw p-values match and independently recalculates the final
maximum of the cohort gate and BH for each available feature.
With the gate, 104 of 320 true effects still passed and there were no
false discoveries. These familiar seeds serve as a regression fixture.
They offer little precision for rare errors.
