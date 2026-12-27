# Motif covariate balance on public ATAC peaks

`check_motif_gc_bias.py` exercises the classic and matched CLI tests with
authentic peak regions from the 10x 500-PBMC ATAC v1.1 data and GRCh38
reference sequence. The null labels are assigned by a predeclared
GC-dependent sampling plan from the real intervals. Width comes from
the BED and baseline accessibility is counted from the original ATAC
fragment ends. Mappability and promoter status are held constant for
this experiment. The sequence searches are exact short consensus words.

Use the fragments and peaks from the [10x Genomics v1.1 dataset](https://www.10xgenomics.com/datasets/500-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-next-gem-v-1-1-1-1-standard-2-0-0).
The source sequence comes from the [UCSC Genome Browser API](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr1;start=950000;end=2950000).

```sh
python3 scripts/check_motif_gc_bias.py target/debug/kira-atac \
  fragments.tsv.gz peaks.bed hg38_chr1_950000_2950000.json
```

The run used 145 actual peaks, 40 of which received a positive label.
The absolute standardized mean difference fell from 0.1555 to 0.0830
for GC and from 0.1988 to 0.0597 for log accessibility. SciPy verified
all classic hypergeometric probabilities independently. Convolution of
the per-stratum hypergeometric distributions gave exact conditional
upper tails of 0.39559, 0.93776 and 0.62352 for the SP1, AP1 and ETS
core patterns. The 19,999 permutation estimates were 0.39235, 0.93460
and 0.62375. An absent panel member retained p = q = 1.

This tests covariate balance and implementation of the conditional
null on authentic sequence and accessibility data. Biological target
sets, external technical effects and whole-genome motif panels need
separate validation.
