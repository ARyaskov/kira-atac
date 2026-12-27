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
