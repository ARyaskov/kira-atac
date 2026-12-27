# Alignment conversion

The input contains one sequencing library. Mates share a read group and read
name. Both primary mappings must be inward facing on the same contig,
agree with the mate fields, and pass the MAPQ and record filters. MAPQ 255
means unavailable. Marked duplicate pairs contribute to support unless
explicitly excluded.

Coordinates are zero-based and half-open. The default `--clipping aligned` uses
CIGAR reference consumption, including deletions and reference skips. With
`--clipping soft` the outer forward and reverse endpoints extend by their
terminal 5-prime soft-clipped lengths. A projected endpoint outside the
contig excludes the pair. Hard clipping contributes zero. Both modes apply
any requested Tn5 shift after resolving the endpoints. Soft clipping is also part of [Cell Ranger ATAC](https://www.10xgenomics.com/support/software/cell-ranger-atac/latest/algorithms-overview/algorithms-overview).
The complete Cell Ranger ATAC pipeline also applies its own alignment and
barcoding rules.

`--mate-barcodes one-or-both` accepts one present tag, and two present tags
must agree. Use `--mate-barcodes both` to require two agreeing tags. A bulk
barcode replaces the tags. Each accepted pair contributes one to support.
Pairs with the same contig, endpoints and barcode share one row.

`--name-sorted` verifies bytewise lexicographic read-name order and expires
incomplete pairs as each name ends. The input order matches
[the samtools sort -N option](https://www.htslib.org/doc/samtools-sort.html).
Other input orders use up to `--max-pending-pairs` outstanding templates.
A template with an observed, identifiable MAPQ-, QC- or chimera-filtered
mate frees any pending partner. A marker preserves this outcome when the
filtered record arrives first.

`--alignment-sort-memory` sets the approximate byte budget per sorting
run. Accepted pairs spill to temporary disk and merge into sorted, deduplicated
output. Pairing, decoder and merge buffers use additional memory.

`--alignment-report` writes record and pair counters as TSV. `unmatched_records`
counts eligible records without an observed matching primary record.
`pairs_with_filtered_mates` counts resolved templates where at least one mate
failed a record filter. Barcode failures, invalid spans, missing mates and
marked duplicate counts retain their respective units. Marked duplicate counts
include accepted pairs when duplicate exclusion is disabled.

## Cross-format regression

Run the optional [HTSlib comparison](../scripts/check_alignments.py) with
pysam 0.24.1 and the built CLI. HTSlib 1.24 encoded and independently
decoded the BAM and reference-backed CRAM files from a controlled SAM
fixture. With a tiny sort budget, QNAME validation, a one-template mate
limit, explicit soft clipping and Tn5 adjustment, each format produced the
same 361 accepted pairs and 28 coordinate and barcode keys. The 23
MAPQ-filtered pairs appeared in the report without becoming unmatched
eligible records. The fixture uses synthetic alignments with known
coordinate and support expectations.

The same script ran on an indexed 100 kb chr20 interval from the
[1000 Genomes NA12878 low-coverage alignment](https://1000genomes.s3.amazonaws.com/phase3/data/NA12878/alignment/NA12878.chrom20.ILLUMINA.bwa.CEU.low_coverage.20121211.bam).
The requested samtools region was 20:10000001-10100000. The 5,818 alignment
records in that slice yielded 2,700 accepted read pairs and 2,492
coordinate-collapsed rows. The complete named fragment output agreed with
an independent count for both the BAM slice and the matching CRAM encoded
without an external reference. Both CLI runs reported 16 eligible reads
whose mates were unavailable in the slice. The source is a bulk WGS
sample, so this comparison validates real paired-record decoding and
fragment-building behavior with a fixed bulk barcode. The controlled
fixture covers ATAC coordinate adjustment and mate barcode agreement.

## Mate geometry

`--pair-geometry ordered` preserves the original requirement of ordered starts
and ends, including ordinary overlaps. `disjoint` forbids overlap.
`containment` additionally accepts nested alignments relative to ordered mode.
`dovetail` also accepts overlapping reads that pass both opposing ends.
Crossed or equal 5-prime coordinates are always rejected. The fragment is
bounded by the forward start and reverse exclusive end, even for nested
pairs. Geometry is evaluated on aligned intervals before optional soft-clip
extension and Tn5 adjustment. Compare the reason counters and length
distribution before changing the default for an assay.
