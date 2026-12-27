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

## Full-depth comparison

Both complete gzip streams passed integrity checks. The input SHA-256
digests, in donor order, are

~~~text
d6712abea249bc8f22a96148fa083f1f2cae5d702d46ec90a30cb1a005ce937c
84925c7da241ca89ced04d51b79e637f6a33f3c7494f57bbc59d65b107561797
~~~

The default local model was used without a fitted rho or sequence
weights. All autosomes and X had selected rows. No Y rows were
selected. These results do not measure the effect of a fitted background.

| Library | Source rows | Cells | Selected rows | Tested bins called | Bins touching study peaks | Study peaks touched | Base Jaccard with study |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GSM5390933 | 8,002,658 | 869 | 6,652,802 | 61,856 | 53,392 | 40,588 | 0.1334 |
| GSM5390934 | 13,200,359 | 1,304 | 11,214,827 | 76,498 | 65,151 | 49,094 | 0.1529 |

The two callsets shared 28,644,500 bases with Jaccard 0.7067. The
consensus CLI agreed exactly with an independent sweep. The supplied
study BED contains 219,136 intervals of width 300 under half-open
interpretation. The sample methods describe 301-base summit windows.
The comparison uses the supplied BED coordinates without expansion.
KIRA calls represent full 500-base tested bins. Most calls touch a study
peak, but most pooled study intervals do not overlap a call in either
individual analysis. Depth, shared bin boundaries, pooling, treatments
and peak width affect these metrics. None measures biological FDR.

- [GEO series GSE178428](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178428)
- [GEO Donor 1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5390933)
- [GEO Donor 2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5390934)
- [UCSC hg19 reference sizes](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes)

## Equal-depth reproducibility

For each donor sample six million fragments uniformly without replacement.
Select study barcodes and collapse collisions first. The sampling
probability on each row is the remaining quota divided by the number
of remaining eligible rows. This preserves coordinate order and uses
constant additional space. The checker rejects incorrect input totals.
The reported cell count is the study cohort before thinning.

~~~sh
python -B scripts/check_geo_donor_peaks.py call target/debug/kira-atac \
  donor1.fragments.tsv.gz hg19.chrom.sizes study-cells.gz a.bed \
  --donor Donor1 --subsample 6652802 6000000 8361
python -B scripts/check_geo_donor_peaks.py call target/debug/kira-atac \
  donor2.fragments.tsv.gz hg19.chrom.sizes study-cells.gz b.bed \
  --donor Donor2 --subsample 11214827 6000000 8362
python -B scripts/check_geo_donor_peaks.py compare target/debug/kira-atac \
  study-peaks.bed.gz a.bed b.bed
~~~

Reuse the same samples for all background policies by preserving the
seeds, row order and Python version. Use fresh output paths. Repeat with
`--rho 0.06` and then with `--bounds donor2.bounds.tsv` for Donor1 and
`--bounds donor1.bounds.tsv` for Donor2. These files come from the
[autosomal background control analysis](LOCAL_PEAK_BACKGROUND.md).
The upper bounds also apply to X in this transfer experiment. Transfer
across depth, chromosomes and barcode populations is an assumption.

The matched comparison used Python 3.14.3, the default 500-base
tested bins, 5,000 and 20,000 base radii and q <= 0.05. The independent
sweep agreed with the public consensus command in all three runs.

| Background | Donor 1 bins | Donor 2 bins | Shared bases | Jaccard |
| --- | ---: | ---: | ---: | ---: |
| Binomial | 59,058 | 58,566 | 24,928,500 | 0.7357 |
| Fixed rho 0.06 | 5,046 | 5,158 | 2,202,000 | 0.7593 |
| Other donor's upper bounds | 0 | 2 | 0 | 0 |

The fixed background retained less than a tenth of the shared bases
despite a higher Jaccard index. Upper bounds eliminated all reproducible
calls. One of the two remaining bins touched the pooled study peaks.
Two empty callsets would have an undefined Jaccard index, reported
as JSON `null`. Matching total fragment counts leaves cell composition,
cell count and per-cell depth uncontrolled. This is a single draw
per donor. The assay lacks independent positive labels for sensitivity.
