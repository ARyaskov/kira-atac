# Negative binomial comparison with edgeR and DESeq2

Execute the reference with Python and NumPy, Rscript, and the two
Bioconductor packages. The verified release used R 4.6.2, edgeR 5.0.1,
and DESeq2 1.54.2 from Bioconductor 3.24.

    python3 scripts/check_nb_references.py target/debug/kira-atac

The input generator is shared with the existing ATAC calibration. The R
reference gets integer counts and sample identities independently of the
KIRA result. It uses the same feature filter, donor pairing or batch
design, treatment contrast, and supplied exposure offsets. The fixed
comparison uses NB2 dispersion 0.1 and a one-degree-of-freedom LRT for
each of 160 peaks with 24 independent samples. KIRA agreed with both
independent fits of the same model.

| Maximum absolute difference | edgeR 5.0.1 | DESeq2 1.54.2 |
| --- | ---: | ---: |
| Log2 rate ratio | 2.86e-5 | 2.32e-5 |
| Likelihood ratio | 4.94e-8 | 2.23e-8 |
| p-value | 2.29e-8 | 6.22e-8 |

For estimated dispersion, KIRA and edgeR used their respective
quasi-likelihood tests and DESeq2 used its likelihood ratio test.
The comparison includes two cohorts in each of six scenarios.
All methods receive the same prespecified label-independent tested
family. The reporter applies BH to each method using that whole family.
Unavailable p-values therefore cannot shorten the correction.
Power includes every simulated true effect, including filtered and
unavailable results.

| Mixed cohort design | KIRA power | edgeR power | DESeq2 power | KIRA unavailable / tested family |
| --- | ---: | ---: | ---: | ---: |
| Balanced | 91.25% | 95.00% | 92.50% | 0 / 320 |
| Unequal depth | 60.00% | 76.25% | 73.75% | 9 / 320 |
| Sparse paired | 18.75% | 40.00% | 28.75% | 64 / 320 |

Mean false discovery proportions for each mixed design were 1.28%,
6.45%, and 0% for KIRA, 2.50%, 8.42%, and 0% for edgeR, and 5.01%,
11.44%, and 0% for DESeq2. Both external methods reported p-values
for every feature in these six mixed cohorts. Different tests and
dispersion moderation produce different estimated-dispersion results.
The small seeded panel measures numerical agreement of fixed NB2
tests and illustrates design-specific differences when estimating
dispersion. It leaves biological calibration and broad power claims open.

- [Bioconductor edgeR release](https://bioconductor.org/packages/release/bioc/html/edgeR.html)
- [Bioconductor DESeq2 release](https://bioconductor.org/packages/release/bioc/html/DESeq2.html)
