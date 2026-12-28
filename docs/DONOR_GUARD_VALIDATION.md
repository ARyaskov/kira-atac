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
by solving the profile score with SciPy on the first contaminated mixed
cohort per donor count and five additional cohorts covering the six
changed decisions. For a donor with observed control and treated
counts x and y, NB2 dispersion alpha, and treated to control expected
rate ratio r including the offset ratio, the fitted control mean u
is the positive solution of

```text
2 alpha r u^2 + [1 + r - alpha (x r + y)] u - (x + y) = 0.
```

For donor-only designs KIRA evaluates this same profile score at
half the fitted log effect. After multiplying by the original sign,
the score must be positive after each omission. Concavity makes this
equivalent to comparing the omitted estimate to half the original
effect. Subtract the largest signed contribution from the total to
check all omissions in linear time. Boundary cases with an all-zero
condition fail. Numerical ties and additional nuisance effects use
explicit fits. In a replay of the 96 cohorts, six decisions changed
from sensitive to stable. Independent root solving confirmed all six,
including two true increases in the 16-pair contaminated panel.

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

All 1,527 independent profile decisions agreed with the guarded command.
Across the full panel, the available 18,315 tests preserved their
original effect and scale estimates. All guarded q-values agreed with
the independent full-family BH calculation.

| Mixed cohorts | True discoveries / 2,304 | False discoveries | Spike-associated false discoveries | Mean FDP |
| --- | ---: | ---: | ---: | ---: |
| Clean, moderated | 981 (42.58%) | 18 | 0 | 2.34% |
| Clean, donor guard | 965 (41.88%) | 15 | 0 | 2.20% |
| Contaminated, moderated | 859 (37.28%) | 24 | 15 | 3.19% |
| Contaminated, donor guard | 855 (37.11%) | 19 | 10 | 1.38% |

There was one wrong-sign discovery on a true effect in the clean
mixed cohorts under both policies. In 24 clean global-null cohorts,
neither mode produced a discovery. For the 24 contaminated
global-null cohorts, the guard reduced total false discoveries
from 9 to 7 and cohorts with at least one discovery from 8 to 6.
The contaminated global-null result leaves a substantial calibration
gap. The reduction in false discoveries comes with a modest power
cost on this panel. These measurements describe a specified assay
contamination model and donor influence rule.

## Historical global-null panel before profile scoring

~~~sh
python3 -B scripts/check_donor_guard.py target/debug/kira-atac \
  --null-validation --replicates 64 --workers 4
~~~

Replicates 36100 through 36163 use fresh random streams for each design.
The 384 input digests were unique and disjoint from the 96 above.
Count each cohort once if any peak passes BH q <= 0.05. With no true
signals, the cohort false discovery proportion is exactly this indicator.
The last column gives pointwise 95% Clopper-Pearson intervals across
independent simulated cohorts for the guarded method.

| Pairs | Spikes | Moderated | Guarded | Guarded interval |
| ---: | --- | ---: | ---: | ---: |
| 4 | No | 8/64 | 6/64 | 3.5% to 19.3% |
| 4 | Yes | 11/64 | 5/64 | 2.6% to 17.3% |
| 8 | No | 9/64 | 9/64 | 6.6% to 25.0% |
| 8 | Yes | 12/64 | 11/64 | 8.9% to 28.7% |
| 16 | No | 3/64 | 3/64 | 1.0% to 13.1% |
| 16 | Yes | 1/64 | 1/64 | 0.04% to 8.4% |

At eight pairs both guarded intervals exclude 5% on the high side.
The intervals have no simultaneous multiplicity adjustment. The guard
alone cannot ensure nominal error control. The observed power gains
at a common nominal threshold do not establish a gain at equal empirical
FDR. The calibration failure also occurs without measurement spikes.
Keep these modes exploratory. Confirmatory use needs calibration on
independent, assay-matched nulls followed by power assessment at a
prespecified validated operating point.
