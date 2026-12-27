# Local peak calling validation

## Inputs and design

The public [10x Genomics 500 PBMC Next GEM v1.1 dataset](https://www.10xgenomics.com/datasets/500-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-next-gem-v-1-1-1-1-standard-2-0-0)
was analyzed by Cell Ranger ATAC 2.0.0 on GRCh38-2020-A. The data are
available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
This validation uses the [fragment prefix procedure](../scripts/benchmark_public.py)
and the published `_peaks.bed` and `_filtered_peak_bc_matrix.tar.gz`
outputs for sample `atac_pbmc_500_nextgem`.

The 8 MiB BGZF prefix has SHA-256
`87903903d66fb05b14dac598ed14e87dfd6dad41be9467cc261d543d37169978`.
After discarding the incomplete tail, it had 812,433 chr1 rows and
45,705 observed barcodes. The filtered matrix archive supplied the 484
producer-called barcodes. All were observed in the prefix. The BED and
matrix archive agree on the full set of 65,908 producer peak intervals.
The BED has SHA-256
`eb011fc26119747eaad3ba5c944db1a23287c0ff3122556dd05771081b6c3e67`.
The matrix archive has SHA-256
`22e867e898b5cf82a1a25aec01c1995c2fc7cdc684313474d94134353eee4587`.

The last observed fragment start was 183,255,789. The experiment used
that coordinate as the half-open upper bound of the offered chr1
dictionary. One input row crossed that limit and was discarded. The
selected barcode set supplied 695,721 fragment rows. Keeping the offered
reference length within the prefix avoids counting the unobserved tail
of chr1 as part of the global background.

The evaluation territory was `chr1:[0,183235500)`. This includes only
complete 500 bp test bins whose largest 20 kb flank has observed
coverage. Results include fully contained tested bins and fully
contained producer intervals. No blacklist or mappability mask was
supplied. Both methods used 500 bp bins, minimum 10 insertions and a
maximum adjusted p-value of 0.05. Local flank widths were 5,000 and
20,000 bp on each side.

## Concordance with the producer

Of the 4,807 Cell Ranger intervals in the evaluation territory, the
following numbers overlap at least one interval from each call set.
Call-side and reference-side percentages each use their corresponding
interval count as the denominator. Base Jaccard uses the union of
intervals within each call set before measuring territory.

| Call set | Calls | Calls overlapping Cell Ranger | Cell Ranger peaks overlapping calls | Base Jaccard |
| --- | ---: | ---: | ---: | ---: |
| Fixed-bin | 9,957 | 8,025 (80.60%) | 4,492 (93.45%) | 0.528 |
| Local, tested bins | 5,819 | 5,458 (93.80%) | 3,640 (75.72%) | 0.499 |
| Local, refined intervals | 5,819 | 5,454 (93.73%) | 3,638 (75.68%) | 0.461 |

The local model called a smaller territory with a larger share of
calls overlapping the producer. It covered fewer producer peaks and
had a lower base Jaccard. Cell Ranger intervals are a comparison to
another analysis method. The comparison estimates agreement on this
prefix and one donor.

## Concordance with MACS3

[MACS3 3.1.0](https://pypi.org/project/MACS3/3.1.0/) ran in its paired-end
FRAG mode using the same offered territory and called barcodes. The
following invocation reads one effective fragment per input row and
uses one thread. The MACS3 log confirms 695,721 selected fragments.

```sh
macs3 callpeak -t fragments.tsv -f FRAG --barcodes called.tsv --max-count 1 \
  -g 183255789 -q 0.05 --threads 1 --process-backend serial -n macs --outdir output
```

MACS3 called 4,121 intervals in the evaluation territory. Of those,
3,607 (87.53%) overlap a Cell Ranger interval. Its calls cover 3,677
(76.49%) Cell Ranger intervals, with base Jaccard 0.404.

| Call set | Calls overlapping MACS3 | MACS3 peaks overlapping calls | Base Jaccard |
| --- | ---: | ---: | ---: |
| Fixed-bin | 6,964 (69.94%) | 3,738 (90.71%) | 0.381 |
| Local, tested bins | 5,323 (91.48%) | 3,339 (81.02%) | 0.521 |
| Local, refined intervals | 5,323 (91.48%) | 3,339 (81.02%) | 0.558 |

The MACS3 FRAG procedure uses fragment pileups. KATAC local tests use
insertions. The comparison checks spatial agreement between these
different definitions of signal. It does not estimate a biological
false discovery rate. The prefix, masks, reference and choice of
method can all affect the reported overlap.

## Independent counts and probability checks

For 24 evenly spaced called bins in genomic order, a Python pass
independently counted the two insertion classes in the bin and both
local neighborhoods. R 4.6.2 `stats::pbinom` calculated the exact tails.
All reported insertion counts matched. Every reported bound was at
least the combined exact tail under the stated local null. The ratio
of reported to exact tail ranged from 1.00 to 20.95 for positive
reference tails. In the synthetic masked regression, R
`stats::pbinom` and `stats::p.adjust(method = "BY", n = 9)`
independently returned p = 1.0365765670052608e-11 and
q = 2.6391979807787513e-10.

## Barcode pseudoreplicates

The 484 called IDs were sorted by the SHA-256 digest of their UTF-8
representation. Alternating IDs formed two disjoint sets of 242 cells
with 349,951 and 345,770 fragment rows. Each set was called separately
through `call-peaks --method local` with the same parameters and
evaluation territory.

| Quantity | Half A | Half B |
| --- | ---: | ---: |
| Local calls | 4,327 | 4,326 |
| Calls overlapping the other half | 3,679 (85.02%) | 3,679 (85.04%) |

Base Jaccard was 0.740 for tested bins and 0.687 for refined intervals.
The split measures reproducibility across cells from one donor and
library. Biological replicate agreement remains to be established.

## Weighted background regression

`scripts/check_peak_calibration.py target/debug/kira-atac` generates a
fixed-seed set of 80 null and 20 planted-signal contigs with five bins
each. The center has 20 times as much baseline exposure per base as
its neighbors. The fixture uses perfectly dependent endpoint positions
to exercise the Bonferroni combination. The check evaluates every
reported p-value against an exact binomial tail calculated independently
and recomputes BY with all 500 prespecified bins.

The uniform model called 80 null and 20 planted peaks at q <= 0.05.
The externally weighted model called zero null and 20 planted peaks.
All reported p-value bounds and adjusted q-values passed the numerical
checks. These results apply to the simulated null, with known weights
and strong planted effects. They do not estimate the biological error
rate of any particular bias track or peak caller.
