# Two-sided paired negative binomial power

`check_moderated_power.py` compares the original KIRA quasi-likelihood
test, the moderated quasi-likelihood test, edgeR and DESeq2 on the same
paired samples and feature counts. The comparison uses two-sided tests
at BH q ≤ 0.05. The [independent global-null panel](DONOR_GUARD_VALIDATION.md)
found excess false discoveries at eight pairs even on clean counts.
Interpret these comparisons at equal nominal thresholds only.

## Design

The panel has 12 independently seeded cohorts for each combination
of 4, 8 or 16 paired donors and the following scenarios.

- A global null.
- Mixed effects with 48 peaks increased and 48 decreased in the treated
  condition out of 192 simulated peaks.
- A global null with measurement spikes.
- Mixed effects with measurement spikes.

The two conditions share each donor's latent peak-specific rate.
The simulator draws NB2 counts using explicit log-normal sample
exposures, with a 1.7-fold multiplier on treated exposure. Peak rates
range from 0.0008 to 0.034 per exposure unit. An abundance-dependent
dispersion trend includes log-normal peak-to-peak variation and
a fivefold increase every nineteenth peak. True log2 changes are
1.25 or -1.25. Contaminated cohorts choose 16 null peaks and replace
one randomly selected count per peak with 12 times that count plus 12.
The corresponding features remain null.

The feature family includes every peak with nonzero counts in at
least four samples, regardless of condition. The same feature order,
count vectors and sample exposures go to all methods. edgeR uses
robust dispersion estimation and robust quasi-likelihood fitting.
DESeq2 uses an LRT with replacement, Cook filtering and independent
filtering disabled. The comparators retain their native estimation
procedures. All BH calculations use the full common family, with
unavailable p-values taking the rank of p = 1. Power counts peaks
missed by the feature filter in its denominator. The report includes
unavailable tests, discoveries by effect direction, discoveries with
the wrong sign, and false discoveries among spiked null peaks.

## Reproduction

Build the current executable and retain an executable built from
`db6952d` as the baseline. Use an environment with NumPy, SciPy,
R, edgeR, DESeq2 and statmod. The script checks every available
KIRA p-value with the SciPy F survival function using the emitted
test statistic and denominator degrees of freedom. It checks every
available q-value with an independent full-family BH pass.

```sh
python3 -B scripts/check_moderated_power.py target/debug/kira-atac \
  --baseline /path/to/baseline/kira-atac
```

Pass a new `--reference-cache` path to retain the baseline and R
results. Omitting the positional binary runs the reference stage
alone. When reusing the cache, the script verifies the baseline
digest and generated input digest for each cohort.

## Results

The comparison ran R 4.6.2, edgeR 5.0.1 and DESeq2 1.54.2. The two KIRA
modes had the same 27,495 eligible hypotheses across 144 cohorts. Each
mode produced 27,467 p-values and q-values that agreed with the
independent calculations. The remaining 28 tests were unavailable
in each KIRA mode. Neither external tool returned unavailable results
in this panel.

| Method | Clean detections / 3,456 | Clean false calls | Clean mean FDP | Spike-panel detections / 3,456 | Spike-panel false calls | Spike-panel mean FDP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original KIRA QL | 1,390 (40.22%) | 22 | 1.35% | 1,295 (37.47%) | 42 | 4.45% |
| Moderated KIRA QL | 1,506 (43.58%) | 27 | 1.52% | 1,331 (38.51%) | 59 | 6.91% |
| edgeR QL | 1,477 (42.74%) | 29 | 1.38% | 1,295 (37.47%) | 46 | 3.34% |
| DESeq2 LRT | 1,369 (39.61%) | 23 | 1.30% | 1,284 (37.15%) | 36 | 3.78% |

Mean FDP is the average of cohort false discovery proportions, assigning
zero when a cohort has no discoveries. Under a clean global null, KIRA
QL, moderated KIRA QL, edgeR and DESeq2 made at least one false discovery
in 4, 5, 4 and 3 of 36 cohorts, respectively. For the corresponding
global null with spikes, the counts were 2, 3, 3 and 2. Thirty-six null
cohorts per scenario give limited precision for rare false discoveries.

| Donor pairs | Original clean power | Moderated clean power | Original power with spikes | Moderated power with spikes |
| --- | ---: | ---: | ---: | ---: |
| 4 | 4.08% | 6.51% | 2.34% | 3.04% |
| 8 | 36.11% | 43.23% | 31.68% | 32.99% |
| 16 | 80.47% | 80.99% | 78.39% | 79.51% |

On clean mixed cohorts the absolute gain was 3.36 percentage points,
with a 95% percentile interval of 2.11 to 4.63 points from 10,000
paired bootstrap resamples of cohorts stratified by donor count.
Decreasing effects detected increased from 622 to 682. Increasing
effects detected rose from 768 to 824. All true discoveries had the
correct estimated sign. With measurement spikes, the gain was 1.04
points with interval -0.03 to 2.14. False calls specifically on spiked
peaks increased from 13 to 29. This result supports higher sensitivity
for clean counts in this simulation and identifies a calibration gap
under contamination. Use the moderated mode for exploratory analysis
with assay-matched controls.

- [edgeR reference](https://bioconductor.org/packages/release/bioc/html/edgeR.html)
- [DESeq2 reference](https://bioconductor.org/packages/release/bioc/html/DESeq2.html)
