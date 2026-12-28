# Paired two-sided calibration with independent null cohorts

Use this optional check when the study has a **prespecified** panel of
independent, assay-matched negative-control cohorts. It checks for evidence
against the complete null before reporting feature discoveries. This
distinction matters for small paired designs where the nominal QL tail
can be inaccurate. The ungated modes keep their original output schema.

## Input and transfer

Use a common peak universe with the same assembly, count units, peak
selection process, exposure definition, filters, sequencing depth regime
and donor design. A control cohort has two conditions with no biological
effect. Each biological donor appears in exactly one cohort. Keep donor
identifiers unique across the collection and stable across repeated use.
The unit of calibration is the independent cohort. Resampling, relabelling
or splitting one donor collection cannot create independent cohorts.
A simulation panel only supports transfer to its assumed data-generating
model.

Example for one control cohort, with samples keyed by sample ID and a
globally scoped `donor_id` column in the metadata:

~~~sh
kira-atac differential --input control01/pseudobulk --metadata control01/samples.tsv \
  --contrast condition,treated,control --method negative-binomial --paired \
  --nb-test moderated-ql --nb-donor-guard --exposure-column exposure \
  --min-nonzero-samples 4 --nb-null-summary --out control01.jsonl
~~~

Collect one such JSON line per cohort in a new file. Keep different
prespecified control strata in separate files. A minimum of 39 cohorts
per file is required for 5% resolution. This minimum gives one attainable
rank at the threshold and little precision in the tail. Prefer many
more controls. In the absence of suitable controls, report the limitation
and keep the uncalibrated analysis exploratory.

~~~sh
kira-atac differential --input study/pseudobulk --metadata study/samples.tsv \
  --contrast condition,treated,control --method negative-binomial --paired \
  --nb-test moderated-ql --nb-donor-guard --exposure-column exposure \
  --min-nonzero-samples 4 --nb-null-reference controls.jsonl --out study.tsv
~~~

Repeat `--nb-null-reference` for additional strata. The two modes require
estimated Pearson dispersion, a two-sided contrast, complete pairs, an
external exposure, and no additional batch or covariate effects. The donor
guard is optional and must agree across targets and controls. The evidence
below uses the guard.

The summary records the number of pairs and retained hypotheses, filter
parameters, guard policy, exposure column, assay and peak fingerprints,
donor fingerprints, a count fingerprint and two statistics. Feature IDs,
contigs and half-open coordinates define the universe before filtering.
Biological stratum keys and values in the selected pseudobulk groups
must agree, irrespective of metadata column order. Supply cell type or
other relevant annotations in `groups.tsv`. The CLI cannot detect a
difference in an omitted annotation. The number of retained peaks can vary.
Known count provenance must match.
Legacy inputs without provenance require independent verification of units
and reference identity. Count fingerprints ignore sample labels and axis
order. Repeated donor hashes or duplicate matrices within or across files
and the target are rejected. Hashes cannot detect all correlated samples,
renamed donors or incorrect metadata. Treat summaries as sensitive study
data. Keep their source manifests and software version together.

## Calculation and interpretation

1. Fit [moderated QL](MODERATED_QL.md) and apply the requested
   [donor check](DONOR_GUARD_VALIDATION.md). Keep unavailable tests at one
   internally and retain NA in the output. Use all retained features in BH.
2. Compute two scores, the minimum BH-adjusted p-value (Simes statistic)
   and the average log p-value. The first favors sparse evidence. The second
   can detect many modest effects. For the logarithm only, floor p-values at
   the smallest positive normal double. Both statistics are smaller for
   stronger evidence.
3. For each statistic and reference file, use
   `(1 + number of controls scoring at or below the target) / (1 + controls)`.
   Include ties. Within a file multiply the smaller of the two ranks by two,
   capped at one. Take the largest combined value across files.
4. In gated TSV output, `p_value` stays at the feature test value,
   `bh_q_value` holds its original BH adjustment, and `cohort_p_value`
   gives the combined rank. `q_value` is the maximum of the last two.
   Threshold this final column. The `nb_test` label ends with `-gated`.

Under the complete null, if the target and all controls in at least one
prespecified file are exchangeable as whole cohorts, each rank in that file
is super-uniform by symmetry. Bonferroni covers the two scores despite
their dependence. Taking the maximum protects against uncertainty about
which file matches. Any discovery requires the combined value to pass.
Hence the probability of any discovery under the complete null is at most
the threshold, marginally over the random reference and target cohorts.
Arbitrary dependence among peaks within a cohort is allowed for this
argument. The result does not give conditional coverage for every frozen
panel. Reusing the same panel also correlates results across target cohorts.

When some peaks truly change, the gate can pass on their evidence. It
cannot repair every feature-level null probability. It either preserves
the entire BH rejection set or suppresses it, so it cannot increase the
false discovery proportion relative to that same BH analysis. A general
mixed-effect FDR guarantee would additionally require valid feature-level
inference. Never choose reference files or test modes by the observed
number of discoveries.

See [Bates et al. on rank calibration](https://arxiv.org/abs/2104.08279)
for related finite-sample principles. Here the ranked observations are
whole cohorts.
