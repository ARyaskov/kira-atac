# Gene accessibility scores

The default gene-activity command counts fragment overlaps in gene bodies,
upstream promoters or both. This yields an integer Matrix Market table.
Coordinates are zero-based and half-open. Gene IDs must be unique in the
BED6 annotation.

Supply --counting insertion with one or more scoring options to write a
real-valued matrix on the same ordered gene and barcode axes.

- --decay-bases D multiplies each insertion by exp(-distance/D), with
  distance to the closest supported transcription start site.
- --alternative-tss PATH supplies one-base BED6 intervals keyed by gene
  ID. Each must be on the same contig and strand and within its gene body.
  Duplicate TSS positions add no extra signal. When a promoter mode is used,
  each alternative TSS also defines a strand-specific upstream promoter.
- --peak-gene-links PATH supplies TSV with fields contig, start, end,
  gene_id and weight, with an optional header. Strength is positive and at
  most one. A link assigns insertions in the interval to its gene on the
  same contig. Each insertion contributes at most once to a gene, using
  the largest of the overlapping link weights and any gene-region weight.
- --ambiguous-cuts discard excludes an insertion assigned to two or more
  genes. The scoring default uses this policy. Choose split to divide
  each gene contribution by the number of candidates or all to permit
  the full weighted contribution to each gene.

The --contig-aliases table applies to the primary gene BED, alternative
TSSs and linked peak intervals. Each fragment supplies a left and a right
insertion using adjusted KATAC coordinates. Two coincident endpoints are still two observations. The
gene_regions.bed sidecar lists the primary regions in row order.
Alternative promoters and linked peaks can extend beyond those regions.
The activity_metadata.json file records the weighting and assignment
settings. Keep the original annotation and link files to reproduce scores.

The scores quantify aggregate chromatin accessibility around each gene.
Use paired RNA data and independent donors to validate any relationship
to transcription. These scores do not identify regulatory causation.
