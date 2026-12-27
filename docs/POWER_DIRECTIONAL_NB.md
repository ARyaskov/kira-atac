# Prespecified directional NB tests

Use `differential --method negative-binomial --nb-alternative greater`
when the planned hypothesis is an increase in the treated-to-control
accessibility rate ratio. Use `less` for a planned decrease. The default
`two-sided` tests for a difference in either direction. Specify the
direction before inspecting the tested contrast. Picking the direction
from the effect estimate for each peak invalidates the one-sided
calibration.

For one coefficient, the signed square root of the NB likelihood-ratio
statistic has an asymptotic normal reference. The signed square root
of the quasi-likelihood F statistic uses a Student t reference with
the same denominator degrees of freedom. The sign is the fitted log
rate ratio for the supplied contrast. Both directions use the same
counts, fit, feature filter, failure handling and BH denominator.
A result unavailable under the two-sided test remains unavailable
under both directional tests. In saved TSV output the `nb_test` value
has a `-greater` or `-less` suffix for directional tests, including
unavailable rows. Two-sided tests keep the original method name.

The paired CLI regression independently derives the signed t
probabilities for a fixed-dispersion fixture. Its positive contrast has
two-sided p = 0.001541425150383802, greater p = 0.000770712575191901,
and less p = 0.9992292874248081. The full three-peak BH correction
gives greater q = 0.002312137725575703.

Run the simulation with NumPy and SciPy.

```sh
python3 -B scripts/check_power_directional_nb.py target/debug/kira-atac
```

This exercise uses separate seeds from the paired-model comparison.
It checks signed t probabilities and BH q-values for eight global-null
cohorts and eight mixed cohorts with predeclared positive effects.
The less alternative is an intentional direction mismatch in the
mixed cohorts. These simulations only support conclusions for the
generated count models.

| Prespecified alternative | Global-null p ≤ 0.05 | Global-null BH calls | Positive effects detected at BH q ≤ 0.05 | False calls in mixed cohorts |
| --- | ---: | ---: | ---: | ---: |
| Two-sided | 56 / 1,280 (4.38%) | 0 | 59 / 320 (18.44%) | 0 |
| Greater | 70 / 1,280 (5.47%) | 0 | 123 / 320 (38.44%) | 2 |
| Less | 51 / 1,280 (3.98%) | 0 | 0 / 320 (0.00%) | 0 |

All reported p-values matched the independent SciPy probabilities at
relative tolerance 2e-8 and absolute tolerance 1e-12. All available
tested-family q-values matched an independent BH calculation.
The greater analysis had mean false discovery proportion 1.26% in the
mixed cohorts. The gain depends on the direction assumption and the
number of hypotheses. With eight null cohorts, rare false discovery
events remain poorly resolved.

## Expanded validation

The same check with `--replicates 64` includes the initial eight seeds
and 56 additional seeds per panel. The frozen model and thresholds
were unchanged. Of 10,240 simulated global-null features, two did
not meet the sample count filter. Five of the 10,238 eligible tests
had unavailable p-values. In mixed cohorts 10,234 features passed the
filter and two results were unavailable. Power uses all 2,560 simulated
positive effects. Mean FDP averages cohort-level proportions, counting
zero discoveries as zero FDP.

| Alternative | Null p ≤ 0.05 | Null cohorts with BH calls | True mixed discoveries | False mixed discoveries | Mean mixed FDP |
| --- | ---: | ---: | ---: | ---: | ---: |
| Two-sided | 370 / 10238 | 1 / 64 | 441 / 2560 (17.23%) | 10 | 0.97% |
| Greater | 456 / 10238 | 1 / 64 | 782 / 2560 (30.55%) | 20 | 1.89% |
| Less | 400 / 10238 | 1 / 64 | 0 / 2560 | 0 | 0.00% |

The smaller panel overstated directional power. The expanded panel
still shows a benefit under a correct direction, at the cost of more
false discoveries. It does not establish calibration for other designs.
