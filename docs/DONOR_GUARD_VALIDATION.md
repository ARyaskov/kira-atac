# Paired donor influence guard

For a paired design, `differential --nb-test moderated-ql --nb-donor-guard`
checks the full model after omitting each informative donor in turn.
A result needs an estimable effect with the same sign and more than
half the original absolute log rate ratio after every omission.
A donor with zero counts in both samples is omitted by the usual
feature model and does not enter the sensitivity checks. The guard
holds the original fitted NB dispersion and sample offsets fixed.
A sensitive peak retains the original effect estimate and test statistic,
with status `donor-sensitive` and p = q = 1. Its position remains in the
full BH family. The other raw p-values remain the same. This check
addresses sensitivity to one donor. Biological variation across donors
can also trigger the guard.

## Validation

The independent comparison uses the [same data-generating process](MODERATED_POWER.md)
with fresh, disjoint seeds for both modes. Its 96 cohorts span three
numbers of donor pairs and four global-null or mixed-effect scenarios,
with eight replicates each. Measurement spikes affect a single sample
at each selected null peak. The generator introduces changes of both
signs in mixed cohorts and uses the same exposure offsets in both runs.

An independent check computes the paired NB treatment coefficient
by solving the profile score with SciPy on one contaminated mixed
cohort per donor count. For a donor with observed control and treated
counts x and y, NB2 dispersion alpha, and treated to control expected
rate ratio r including the offset ratio, the fitted control mean u
is the positive solution of

```text
2 alpha r u^2 + [1 + r - alpha (x r + y)] u - (x + y) = 0.
```

The scalar root finder then solves the treatment score with the
profiled control and treated means, for the full fit and for each
donor omission. The check compares the resulting flags with the CLI
and verifies that unavailable fits and original test statistics are
preserved. It independently computes the BH adjustment in every
cohort.

```sh
python3 -B scripts/check_donor_guard.py target/debug/kira-atac
```

## Results

All 572 independent profile decisions agreed with the guarded command.
Across the full panel, the available 18,315 tests preserved their
original effect and scale estimates. All guarded q-values agreed with
the independent full-family BH calculation.

| Mixed cohorts | True discoveries / 2,304 | False discoveries | Spike-associated false discoveries | Mean FDP |
| --- | ---: | ---: | ---: | ---: |
| Clean, moderated | 981 (42.58%) | 18 | 0 | 2.34% |
| Clean, donor guard | 965 (41.88%) | 15 | 0 | 2.20% |
| Contaminated, moderated | 859 (37.28%) | 24 | 15 | 3.19% |
| Contaminated, donor guard | 853 (37.02%) | 19 | 10 | 1.38% |

There was one wrong-sign discovery on a true effect in the clean
mixed cohorts under both policies. In 24 clean global-null cohorts,
neither mode produced a discovery. For the 24 contaminated
global-null cohorts, the guard reduced total false discoveries
from 9 to 7 and cohorts with at least one discovery from 8 to 6.
The contaminated global-null result leaves a substantial calibration
gap. The reduction in false discoveries comes with a modest power
cost on this panel. These measurements describe a specified assay
contamination model and donor influence rule.
