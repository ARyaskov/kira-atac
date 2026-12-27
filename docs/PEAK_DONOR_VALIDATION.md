# Local peak calls in public donor alignment subsets

The assay inputs are released human NK-cell ATAC alignments processed
against GRCh38. The two assays have distinct donor accessions.

| Dataset | Donor | Public alignment file |
| --- | --- | --- |
| [ENCSR305QTE](https://www.encodeproject.org/experiments/ENCSR305QTE/) | ENCDO311UBW | [ENCFF890QXV](https://www.encodeproject.org/files/ENCFF890QXV/) |
| [ENCSR044ATC](https://www.encodeproject.org/experiments/ENCSR044ATC/) | ENCDO911LCI | [ENCFF498XUR](https://www.encodeproject.org/files/ENCFF498XUR/) |

Use each BAM or a complete byte prefix containing at least the first
20,000 alignments. HTSlib extracts that many records from each source.
The independently calculated fragment template coordinates and
collapsed support counts must match KIRA before peak calling.

```sh
python3 scripts/check_local_donor_peaks.py target/debug/kira-atac \
  ENCFF890QXV.bam ENCFF498XUR.bam --htslib /path/to/libhts \
  --assembly GRCh38 --records 20000
```

The shared interval was chr1:52000-630000, zero-based and half-open.
The script clips to a common interval on the 500 bp testing grid so
that the terminal partial window does not enter the comparison.
There were 337 and 95 retained fragment observations. Local calling
reported one window from each donor. The windows covered different
bases, giving Jaccard 0. The independent interval sweep likewise
found no consensus bases. The source read batches are small
coordinate-ordered prefixes near the beginning of chr1. The result
exercises independent donor workflows. Donor reproducibility at full
sequencing depth remains outside this test.

## Full-depth local calls on primary nuclear chromosomes

The command `call-peaks --method local --adjusted-fragments` accepts
a grouped fragment TSV or gzip file, including stdin. This flag asserts
that upstream processing already collapsed duplicates and adjusted
endpoints. Every contig must occupy one contiguous group in the selected
population. A repeated group fails. The method retains the current
contig's distinct cut sites and the significant candidates, with one
genome-wide correction. For smaller workspaces the KATAC path supports
bounded blocks with halos.

Run `python3 scripts/check_primary_peaks.py target/debug/kira-atac
fragments.tsv.gz singlecell.csv peaks.bed genome.chrom.sizes` for each
[PBMC library](PUBLIC_ATAC_CHEMISTRY_VALIDATION.md). The references were
the UCSC [hg19](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes)
and [hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes)
chromosome sizes. All chromosome 1 through 22, X and Y fragments from
producer-called cells were retained. No thinning, blacklist, sequence
weights or mappability masks were applied. A separate Python interval
sweep measured overlap of tested 500 bp windows with producer peak unions.

| Library | Cells | Fragment rows | Called windows | Producer peaks | Shared bases | Jaccard |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| v1 | 413 | 6,146,285 | 57,417 | 126,180 | 26,577,672 | 0.30484 |
| v1.1 | 484 | 9,296,524 | 77,435 | 65,887 | 31,324,361 | 0.48715 |

These data share a nuclei preparation. They establish full-depth performance
and within-library agreement. They do not establish cross-donor
reproducibility or sensitivity against a biological truth set.
