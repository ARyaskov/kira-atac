# Whole-genome ATAC chemistry comparison

The comparison uses the 500-PBMC v1 and v1.1 chemistry libraries from
10x Genomics. The source libraries share a nuclei preparation. The
original assays have different sequencing chemistry and Cell Ranger
versions. Their reference assemblies also differ. Use each library's
original assembly and producer peaks. Peak concordance here is within
a library.

- [v1, Cell Ranger ATAC 1.2.0, hg19](https://www.10xgenomics.com/datasets/500-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-v-1-0-1-1-standard-1-2-0)
- [v1.1, Cell Ranger ATAC 2.0.0, GRCh38](https://www.10xgenomics.com/datasets/500-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-next-gem-v-1-1-1-1-standard-2-0-0)

Use the source fragments, peaks BED and per-barcode CSV from each dataset.

```sh
python3 scripts/check_atac_chemistries.py target/debug/kira-atac v1 \
  v1.fragments.tsv.gz v1.peaks.bed v1.singlecell.csv \
  --assembly hg19 --every 128 --mode octave --mode exact
python3 scripts/check_atac_chemistries.py target/debug/kira-atac v11 \
  v11.fragments.tsv.gz v11.peaks.bed v11.singlecell.csv \
  --assembly GRCh38 --every 128 --mode octave --mode exact
```

The script reads each complete compressed table and samples each fragment
row with fixed probability 1/128 using a fixed seed. Depth is the number of
sampled rows per barcode. The sampled fragment set spans the genome.
Omit `--every` for an unthinned run with adequate scratch space.
The script uses the maximum observed coordinate per contig as a working
dictionary. Supply actual chromosome sizes in production.

For a barcode the independent oracle counts each fragment body intersecting
the union of producer peaks once. It then estimates a conservative upper
tail with held-out producer-negative controls and applies BY correction.
The script checks the CLI's fragment totals, overlap totals, p-values,
q-values and minimum attainable adjusted p-value. Of the producer-negative
barcodes, the random fixed split reserves half as controls and half as
unlabeled evaluation barcodes. Producer labels are part of the calibration
exercise and should not be interpreted as independent cell identities.

| Quantity | v1 | v1.1 |
| --- | ---: | ---: |
| Original fragment rows | 8,294,855 | 10,891,721 |
| Original barcodes | 151,688 | 219,780 |
| Sampled fragment rows | 65,107 | 85,404 |
| Sampled barcodes | 5,450 | 7,659 |
| Observed producer cells | 412 of 413 | 484 of 484 |
| Testable producer cells, octave | 297 | 466 |
| Testable producer cells, exact | 26 | 35 |
| Called cells at q <= 0.05, either mode | 0 | 0 |

Using the observed producer cells, whole-genome local calling from the
sampled fragments returned 16 fixed windows for v1 and 298 for v1.1.
Their base Jaccard relative to producer peaks was 0.0000941 and 0.002578.
This comparison includes large differences in sequencing depth and
statistical peak definitions. The scarce calls at reduced coverage
motivate caution when applying these tests to shallow libraries.
A full-depth cross-donor comparison on a common assembly remains open.
