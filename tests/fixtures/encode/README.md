# ENCODE ATAC fragment regression

Three proper pairs come from the first 25,000 alignments of the ENCODE
bulk ATAC file [ENCFF432AKT](https://www.encodeproject.org/files/ENCFF432AKT/)
on GRCh38. The [larger comparison](../../../docs/REAL_ATAC_ALIGNMENTS.md)
describes this prefix. We replaced query names, kept the original mandatory
fields including bases and qualities, removed auxiliary fields and retained
the chromosome 1 entry from the reference dictionary.

The first pair overlaps and the other two are disjoint. Each read has
a 101M CIGAR. The expected half-open Tn5 endpoints are the forward
one-based POS minus one plus four, and the reverse one-based POS minus
one plus 101 minus five. The three forward and reverse positions are
10414 and 10499, 49881 and 50418, and 181308 and 181411.

The original prefix had no marked duplicates. The fourth pair, named
`flagged`, is a copy of pair2 with the SAM duplicate bit set on both
records. Including it increases support at just one interval.

SAMtools 1.25 generated the two binary fixtures from the coordinate-sorted
SAM. CRAM uses reference-free encoding so the test needs no genome download.

```sh
samtools view --no-PG -b -o atac.bam atac.sam
samtools view --no-PG -O cram,version=3.0,no_ref=1 -o atac.cram atac.sam
```
