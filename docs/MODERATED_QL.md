# Two-sided empirical moderation of NB residual scales

Use `differential --method negative-binomial --nb-test moderated-ql`
for a prespecified two-sided analysis of a panel of comparable peaks.
Supply biological sample IDs, a paired donor design where appropriate,
and justified exposure offsets. Existing LRT and quasi-likelihood modes
keep their prior behavior except for handling tied trend abundances.
The new mode requires an estimated dispersion, at least 24 converged
features and positive residual degrees of freedom. It does not accept
one-sided alternatives or a fixed dispersion. The output uses the
existing NB TSV schema with `nb_test=moderated-ql`.

## Procedure

1. Fit the full and null NB2 models with the same abundance trend and
   offsets. The default trend uses leverage-adjusted Pearson estimates.
   `--nb-dispersion cox-reid` selects adjusted profile estimates instead.
   Ties in abundance stay together. Profile out donor pairs with two
   zero counts, preserving the original multiple-testing family.
2. For converged features, write d for residual degrees of freedom
   and v for full residual deviance divided by d. Group by log abundance
   into up to ten equal-frequency strata, targeting at least 48 features
   per group. Keep ties together and pool small groups. The contrast
   sign and the likelihood ratio are not inputs to estimation.
3. Limit v for moment estimation to max(1, Q3 + 3 IQR) using order
   statistics at zero-based indices floor(n/4) and floor(3n/4).
   Estimate m as the mean limited v and m2 as the mean of limited v
   squared divided by (1 + 2/d). Both averages exclude the feature being
   tested. The stratum, initial NB trend and clipping threshold are shared.
4. Under the approximation v given Q follows Q times chi-square(d)/d,
   these moments target E[Q] and E[Q squared] before clipping. A scaled
   inverse chi-square prior has squared coefficient of variation
   2/(nu-4). Set nu to 4 + 2 m squared / (m2 - m squared), capped at the
   other features' total residual degrees of freedom. Use the cap when
   the estimated between-feature variance is nonpositive. Features above
   the outlier fence receive zero prior degrees of freedom.
5. Use `max(1, (d v + max(0, nu-2) m)/(d+nu))` as the scale. Test the
   likelihood ratio divided by this scale against F(1, d+nu). Keep all
   retained hypotheses in BH, including unavailable tests as one.
   Outputs expose the fitted scale, statistic and denominator df.

## Scope

This is an experimental method-of-moments approximation. Neither the
chi-square residual approximation at low counts nor independence of
neighboring peaks is exact. Clipping trades bias for robustness. A
large residual scale flags a noisy feature but cannot identify every
influential observation. Check sensitivity to individual donors and
assay-specific false discoveries before confirmatory use. Never choose
between modes after comparing the numbers of discoveries.

The [edgeR reference manual](https://bioconductor.org/packages/release/bioc/manuals/edgeR/man/edgeR.pdf)
describes a related QL framework. Its small-count and prior estimation
procedures differ from the estimator implemented here.
