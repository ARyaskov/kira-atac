# Differential accessibility calibration checks

The fixed-dispersion reference checks the public command against R 4.6.2
and MASS 7.3-66 on a paired design with batch and a numeric covariate.
The observed absolute errors were 1.5e-9 for the log2 rate ratio,
3.1e-11 for the likelihood ratio and 2.9e-13 for its p-value. A separate
fixed-dispersion QL fixture checks an R F upper-tail probability and
records an unavailable coefficient for a feature with one condition
entirely zero. A regression with 2 and 10 samples compares Cox-Reid
dispersion to a profile evaluated by R dnbinom and optimize.

The calibration script draws independent Gamma-Poisson counts using a
predeclared log-spaced abundance range and a declining NB2 dispersion.
There are 160 features per cohort, with either all null or every fourth
feature simulated at a twofold effect. The balanced design has 24 samples.
The unequal-depth design has 14 controls and 4 treated samples, with
12-fold higher exposure in the treatment group. The sparse paired design
has eight donors with a shared effect within each pair and one sample per
condition. Both independent designs include a balanced batch covariate.
The analysis retains features with positive counts in at least four samples,
uses the known simulated exposure, and compares QL and LRT on each identical
cohort. The default runs eight seeds in each of six scenarios. Discovery
uses BH q <= 0.05. Power includes all simulated alternatives in the
denominator, including filtered and nonconvergent features.

| Design | QL mixed mean FDP | LRT mixed mean FDP | QL power | LRT power |
| --- | ---: | ---: | ---: | ---: |
| Balanced | 0.0168 | 0.0536 | 0.8844 | 0.9406 |
| Unequal depth | 0.0298 | 0.0973 | 0.6031 | 0.7063 |
| Sparse paired | 0.0000 | 0.0590 | 0.1781 | 0.4406 |

In all-null cohorts, QL nominal rejection fractions were 0.0375, 0.0468,
and 0.0309 for the three settings. No all-null QL cohort had a BH
discovery in this assessment. LRT had discoveries in two of the eight
unequal-depth null cohorts and one of the eight sparse paired null cohorts.
In the sparse paired mixed setting, 243 QL fits had an unavailable or
boundary estimate (1,280 features generated in total). The lower false
discovery proportion here comes with a substantial power cost. These
small synthetic cohorts exercise specific designs and do not establish
FDR on biological replicates or equivalence with edgeR or DESeq2.

Run the reference and simulation separately against the compiled binary.

    python3 -B scripts/check_differential.py target/debug/kira-atac
    python3 -B scripts/check_differential_calibration.py target/debug/kira-atac
