# Independent ATAC quality-control validation

The public [10x 500 PBMC Next GEM v1.1 dataset](https://www.10xgenomics.com/datasets/500-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-next-gem-v-1-1-1-1-standard-2-0-0)
provided 812,432 fragment rows across 45,705 observed barcodes. The test
used the same chr1 prefix, bounded contig length and reference peak file
as [peak validation](PEAK_VALIDATION.md). All 4,807 producer intervals
within the declared chr1 prefix served as the peak universe. The probe
included all observed barcodes. Its metrics therefore include low-depth
barcodes as well as cells reported by the producer.

## Annotation and cut-site contract

The [UCSC hg38 RefSeq curated track API](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom=chr1;start=1000000;end=10000000)
returned 452 transcript rows from its 2025-08-13 track in the interval
chr1:[1000000,10000000). Translate each row to a one-base BED6 interval at
the plus-strand txStart or minus-strand txEnd minus one. Retain positions
in the query interval, then deduplicate and sort by contig, position and
strand. The 236 retained, strand-specific sites use the same assembly
coordinates as the input. The combined annotation and prefix form a
bounded technical comparison. They are insufficient for whole-genome
biological filtering thresholds.

The oracle independently counted body overlaps against a union of the peak
intervals. It compared the count of overlapping rows divided by all rows,
the support of overlapping rows divided by all support and the intersecting
endpoints divided by twice the fragment count. The KIRA endpoint convention
for the half-open table was start and end minus one. Exact barcode names,
the underlying integer counts, all three ratios and the fragment-length
histogram agreed.

## Window comparisons

| Window convention | Centers | Flank distances | Defined barcodes | Oriented insertion events |
| --- | --- | --- | ---: | ---: |
| Signac 1.17.1 fast | -500 to +500 | 901 to 1000 | 639 | 107,945 |
| ArchR default | -50 to +50 | 1901 to 2000 | 480 | 121,994 |

The independent script ran the public QC command separately with each
window and verified each barcode's numerator and denominator, each
available density ratio and the exact strand-oriented offset profile.
The windows come from [Signac TSSFast](https://github.com/stuart-lab/signac/blob/1.17.1/R/region-enrichment.R)
and [ArchR createArrowFiles](https://www.archrproject.com/reference/createArrowFiles.html).
End points and clipped callable bases follow KIRA conventions. A barcode
with zero flank counts gets NA in the default native profile. Signac TSSFast imputes mean cohort
flank accessibility for these barcodes. Full Signac TSS and ArchR pipelines
were outside this numerical comparison.

## Opt-in profiles

Use `qc --qc-profile signac-fast` or `run --qc-profile signac-fast` to
select the first window convention, exclude 147 bp from the mononucleosome
class and replace zero flank counts with the cohort mean, including zeros.
The cohort consists of all observed barcodes presented to QC before cell
selection. All 45,705 barcodes on the prefix received defined scores under
this rule, compared with 639 without imputation. A cohort with zero total
flank signal still produces NA. A defined score alone cannot establish cell
identity. The `archr` profile selects the second set of windows and retains
native length bins and zero handling. Both opt-in profiles matched the
independent calculations above, including the imputed denominator where
applicable. Explicit window arguments to `qc` override individual distances.
The summary JSON records the selected profile and actual windows.

## Nucleosome metric

The test compiled and ran
[Signac groupCommand 1.17.1](https://github.com/stuart-lab/signac/blob/1.17.1/src/group.cpp)
through Rcpp on the same fragment rows. Named fragment totals, support
totals and nucleosome-free counts agreed. The documented KIRA
mononucleosome bin includes 147 bp and excludes 294 bp. The Signac code
excludes both endpoints. Applying the exact 147 bp count per barcode
reconciled every mononucleosome value, including 1,497 boundary rows
across 629 barcodes. The nucleosome signal is a ratio derived from these
bins. Cross-tool thresholds should account for this bin choice and the
treatment of zero denominators.

## Reproduction

Run [check_qc.py](../scripts/check_qc.py) with the binary, the bounded
chr1 fragment table and corresponding KATAC, the declared sizes, the
producer peaks retained within the prefix, and the one-base TSS BED.
Use the optional Signac group.cpp input to repeat the Rcpp comparison.

The BED3 file with the producer intervals in original order had SHA-256
5da43e4bf10ba821acdb477334513023901b602d3990eb43a9e808133972b267.
The BED6 file used sequential IDs tss_1 through tss_236 and score zero.
Its SHA-256 was
587726914129ccc991ee52e2b79dfe7cc0452db2152d0dd3e14ad6962f90c3c5.

## ArchR TSS score normalization

The `archr-tss` profile also applies the score formula in ArchR
1.0.3. It counts against distinct TSS coordinates without regard to
strand after resolving each stranded BED TSS to one base. The offset
profile uses genomic orientation in this mode. A TSS is scored as
two times the center count per nominal window base divided by the
larger of 0.2 and the flank count per nominal single-flank base. Counts
are summed across sites before this calculation. Scores are reported
to three decimal places. Nominal lengths remain unchanged if windows
abut a contig boundary. KIRA continues to use the adjusted-cache cut
coordinates and its own fragment admission rules.

For a 101-base center with two cuts, zero flank cuts give 0.198. Forty
cuts across two 100-base flanks give 0.099. The regression checks
both cases using the QC command and the complete single-library
workflow. The original `archr` profile retains its window-only
convention and returns NA when the flank denominator is zero.

The normalization follows [ArchR 1.0.3 CreateArrow.R](https://github.com/GreenleafLab/ArchR/blob/v1.0.3/R/CreateArrow.R).

The independent reference reproduced both values by executing the
released R function in R 4.6.2 with GenomicRanges. The fixture replaces
Arrow input and counting with in-memory endpoint ranges and counts
overlaps independently. The release function generates the windows,
deduplicates sites, and computes the reported scores.

    python3 scripts/check_archr_tss_formula.py ArchR-1.0.3/R/CreateArrow.R

A separate [Arrow workflow check](VALIDATION_ARCHR_WORKFLOW.md) runs the
installed ArchR release and independently compares its public TSS and
gene score outputs with KIRA.
