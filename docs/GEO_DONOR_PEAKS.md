# Donor-resolved primary chromosome peaks

The checker uses one-hour control libraries from two independent PBMC
donors in GSE178428. The original input is the published BAP
duplicate-resolved Tn5-adjusted four-column fragment table on hg19.
It has no support column. The adapter assigns support one and removes
post-merge collisions within a barcode at identical coordinates.
It selects study-annotated cells and verifies that each selected barcode
has observed fragments. The metadata writes the condition prefix as
`Control_1h` while the fragment table uses `Control_1hr`. The adapter
requires the exact experiment and donor label before translating that
prefix. It preserves the barcode suffix. It requires all autosomes in
the selected input and uses only the primary nuclear chromosomes.

The two fragment files are
`GSM5390933_Control_1hr_Donor1_S1.fragments.tsv.gz` and
`GSM5390934_Control_1hr_Donor2_S1.fragments.tsv.gz`.
The series supplies `GSE178428_PBMCs_stim_scATACseq_cellMeta.txt.gz`
and `GSE178428_PBMCs_stim_peaks.bed.gz`. Supply hg19 chromosome sizes.

~~~sh
python scripts/check_geo_donor_peaks.py call target/debug/kira-atac \
  donor1.fragments.tsv.gz hg19.chrom.sizes study-cells.gz donor1.bed --donor Donor1
python scripts/check_geo_donor_peaks.py call target/debug/kira-atac \
  donor2.fragments.tsv.gz hg19.chrom.sizes study-cells.gz donor2.bed --donor Donor2
python scripts/check_geo_donor_peaks.py compare target/debug/kira-atac \
  study-peaks.bed.gz donor1.bed donor2.bed
~~~

The command accepts gzip input on standard input by specifying `-` for
the fragment file. An independent interval sweep compares both calls
with the study peak union and verifies the exact between-donor consensus.
The study peaks were constructed using pooled discovery across groups
including these donors. They serve as a reference callset. Agreement
cannot estimate sensitivity against independent biological truth.

The synthetic test passes through the CLI on a 22-autosome fixture. It
checks exact counts after barcode selection and coordinate deduplication,
rejects swapped barcode identities and verifies consensus distances.

~~~sh
python scripts/check_geo_donor_peak_fixture.py target/debug/kira-atac
~~~

The official GEO metadata and first complete records of both fragment
files were verified. The full transfer timed out, and the alternate
range requests returned HTTP 503. No whole-genome overlap numbers were
recorded for this donor pair. The checker rejects incomplete gzip input
before publishing calls.

- [GEO series GSE178428](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178428)
- [GEO Donor 1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5390933)
- [GEO Donor 2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5390934)
- [UCSC hg19 reference sizes](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes)
