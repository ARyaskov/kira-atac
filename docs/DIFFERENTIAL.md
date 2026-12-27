# Differential accessibility

Aggregate raw ATAC counts by biological sample and a cell population with
`pseudobulk --group-by cell_type`. Use `--stratum cell_type=B_cell` on
`differential` for a B cell comparison. Repeat the flag to select several
grouping fields, such as cell type and tissue. Each comparison must contain
a single value for every remaining grouping field. A grouping field that
also defines a sample-level design term must agree with sample metadata.

Use a unique `sample_id` for each biological sample. If sample metadata has
a `donor_id` column, the command checks it for repeated biological units.
Use `--donor-column` to specify a different column. If donor metadata is
absent, each sample is assumed to be an independent donor. Supply donor
metadata when multiple samples came from the same individual. Aggregate
technical replicates upstream.

## Permutation test

This is the default. The statistic is the treated-minus-control mean of
log2(1 + CPM), with the column total computed from the supplied features.
The test assumes exchangeable biological samples. If `batch` is present in
sample metadata, the permutation test requires the samples to share a batch.
It prints the lower bound on attainable p-values. For 2 treated and 2 control
samples the exact two-sided floor is 1/3. The plus-one floor for 9,999 simulated
draws is 1/10,000.

To apply condition-independent filtering, specify `--min-total-count` and
`--min-nonzero-samples`. These thresholds use only the selected population.
Feature filtering leaves the library totals unchanged. BH adjustment covers
the retained hypotheses.

## Export for external analysis

Use `--design-out design.tsv --counts-out raw-pseudobulk` to export selected
sample columns in their analysis order. The design uses pseudobulk group IDs
as its first column. In the raw MEX bundle, `barcodes.tsv.gz` gives those same
IDs in column order. All original features are exported so external analysis
can reproduce library totals or apply its own thresholds. Read the
`treated` column as a binary design term, `donor_id` and `batch` as factors
where applicable, and `exposure` as the library size for the log offset.
