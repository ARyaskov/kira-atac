# Peak calling

`call-peaks` operates on Tn5-adjusted fragment rows. Each row supplies one
insertion at its start and one at its last represented base. Read support is
separate from the count of insertions. Deduplicate inputs when rows are
intended to represent distinct molecules. Use a genome size dictionary and
mask files from the fragment reference.

## Methods

- `--method fixed-bin` is the default. It tests the fixed windows against a
  uniform genome-wide null with a Benjamini–Hochberg adjustment. Its seven
  output columns and default behavior retain the original contract.
- `--method local` tests the same fixed grid with local backgrounds. Supply
  `--blacklist` and `--unmappable` as BED files of excluded intervals. Both
  insertion counts and lengths exclude the union of these intervals.
  `--background-radius 5000,20000` is the default series of flank widths on
  each side of a bin. Widths are clipped at the contig boundaries and can
  also be specified explicitly. The tested bins depend only on the
  reference, masks and bin width.

For each scale and endpoint class, the test conditions on the count in the
bin and its two flanks together. Under a null of no enrichment and equal
baseline rate per callable base, the bin count is bounded by a binomial
with probability equal to the callable bin width divided by the combined
callable width. The implementation uses the conservative one-sided
Chernoff bound for this binomial tail. It requires enrichment at every
scale for a given endpoint class by taking the largest tail bound.
Bonferroni combines the two endpoint classes and permits dependence
between endpoints of one fragment. Empty bins, bins below
`--min-insertions` and bins with zero callable bases in a required flank
pair contribute a p-value of one to the multiplicity calculation. Fully
masked bins have zero exposure and are outside the tested universe.

Use `--background-weights` to supply a predeclared relative insertion
rate per base from an independent reference or control. The file contains
tab-separated contig, start, end and positive integer weight. An optional
fifth field gives a different weight for right endpoints. The intervals
must tile all supplied contigs without gaps or overlaps. Exclusion masks
remove exposure and insertions together. Relative weight units cancel
in the local probability, so a floating-point baseline may be scaled
and quantized before use with a declared precision. A constant track
recovers the uniform exposure model. A track estimated using independent
mappability, GC or Tn5 sequence-bias information can model variation
within callable sequence. Estimating these weights from the same signal
being tested can bias the p-values. The model assumes independent
fragment rows and weights proportional to the true null rate.

The local method applies the [Benjamini–Yekutieli adjustment](https://doi.org/10.1214/aos/1013699998)
across every bin with callable bases. This controls the false discovery rate
under arbitrary dependence among valid individual p-values. The harmonic
factor uses the exact finite sum through 4096 terms and a conservative
integral bound for the remaining terms. Dependence between fragment rows,
transposase sequence preferences, and differences in regional mappability
within the callable bases can invalidate the binomial model. The mask
addresses known inaccessible positions supplied by the caller. Establish
biological reproducibility with independent samples and compare local calls
with matched references before drawing biological conclusions.

## Output and independent samples

Local output is headerless. It uses BED4 followed by the insertion count,
p-value, q-value, zero-based summit, tested start, and tested end. The summit
is the most occupied callable base within the tested bin, with ties favoring
the leftmost base. The first three columns span the observed cut sites in
the contiguous callable segment containing the summit. The name records the
tested bin as `contig:start-end`. The insertion count and statistics apply
to the full callable part of the tested bin. The refined boundaries and
summit are descriptive. Export with `--peak-boundaries tested` to put
the prespecified test interval in the primary BED columns. The summit,
tested coordinates, counts and probabilities remain identical. Use this
option for analyses that require the interval to match the statistical
test. The 10-column schema is listed in
[peak-output.json](peak-output.json).

Run one call per biological replicate and selected cell population.
`--barcodes` accepts one full cache barcode per line and rejects missing or
repeated IDs. Keep an explicit sample label on each result. For overlapping
reproducible peaks, pass independently called BED outputs to
`consensus-peaks` with a separate sample key for each biological replicate.
That operation counts distinct samples by genomic overlap.

```sh
kira-atac call-peaks --input donor-a.katac --sizes genome.sizes \
  --method local --blacklist blacklist.bed --unmappable unmappable.bed \
  --barcodes donor-a-b-cells.tsv --out donor-a.bed
kira-atac call-peaks --input donor-b.katac --sizes genome.sizes \
  --method local --blacklist blacklist.bed --unmappable unmappable.bed \
  --barcodes donor-b-b-cells.tsv --out donor-b.bed
kira-atac consensus-peaks --input donor-a=donor-a.bed --input donor-b=donor-b.bed \
  --min-samples 2 --out b-cell-consensus.bed
```

The regression fixtures compare a masked bin with an exact binomial tail
and a finite multiple-testing formula. They also include a raised regional
background where a nearby flank identifies the lack of local enrichment
that a wider neighborhood misses.

For a pairwise base Jaccard calculation and an independent check of the
consensus regions, use one callset per donor with
`scripts/check_peak_replicates.py BINARY --assembly GRCh38 --input donor-a=peaks-a.bed --input donor-b=peaks-b.bed`.
Before comparing inputs, match populations, assemblies, eligibility
criteria and BED interval definitions. The reported overlap quantifies
reproducibility in territory and does not estimate biological FDR.

The consensus verifier also ran on released GRCh38
IDR-thresholded ENCODE NK-cell peaks from two distinct donor accessions.
[ENCSR305QTE](https://www.encodeproject.org/experiments/ENCSR305QTE/) supplied
75,496 intervals from [ENCFF024NFM](https://www.encodeproject.org/files/ENCFF024NFM/)
for donor ENCDO311UBW. [ENCSR044ATC](https://www.encodeproject.org/experiments/ENCSR044ATC/)
supplied 106,555 intervals from [ENCFF774APK](https://www.encodeproject.org/files/ENCFF774APK/)
for donor ENCDO911LCI. The independently calculated consensus matched
23,279,488 bases out of a 39,650,776-base union, giving base Jaccard
0.587113. This checks interval-level consensus across external donor
callsets. Both input files contain peaks called by the ENCODE pipeline.
It does not calibrate KIRA peak inference on raw fragments.

Compressed file SHA-256 values were
`a4485a4f0fb29b54e3274eb24bddaef1941b3322706c286575dc2cb9f29ccf84`
for ENCFF024NFM and
`59fbd65ce09a97a88594e50cbb27f38b76b262bb5ceeb5cea0249eb51e99ec54`
for ENCFF774APK.
