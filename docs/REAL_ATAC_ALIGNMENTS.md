# Pair geometry on real ATAC alignments

The public ENCODE paired-end bulk ATAC library [ENCFF432AKT](https://www.encodeproject.org/files/ENCFF432AKT/)
contains filtered GRCh38 alignments. A partial network download supplied
the header and the first 25,000 records. HTSlib 1.24 rewrote those records
as complete SAM, BAM and reference-free CRAM files. The comparison retained
the original coordinates, CIGAR, mate fields and read names.

| Geometry | Accepted pairs | Unique rows | Short rows | Mononucleosome rows |
| --- | ---: | ---: | ---: | ---: |
| Disjoint | 19 | 19 | 0 | 3 |
| Ordered | 123 | 123 | 91 | 16 |
| Containment | 123 | 123 | 91 | 16 |
| Dovetail | 123 | 123 | 91 | 16 |

All twelve format and geometry combinations matched the independent
Python endpoint counts exactly, including duplicate support. The script
compared QC length classes with the counts computed directly from those
expected spans. The short class includes sizes below 147 bases. The
mononucleosome class spans 147 through 293 bases. These results describe a
short coordinate window in one filtered BAM. Containment and dovetail did
not add any pairs in this window. The synthetic fixture tests cases where
each of those policy changes adds a pair.

Run the independent check using a local BAM or a prefix that contains at
least the requested number of complete records.

~~~sh
python3 -B scripts/check_real_atac_alignments.py \
  target/debug/kira-atac ENCFF432AKT-prefix.bam \
  --htslib /path/to/libhts.dylib --records 25000
~~~

The BAM is available through the [ENCODE file download](https://www.encodeproject.org/files/ENCFF432AKT/@@download/ENCFF432AKT.bam).
The public object supports byte ranges. The entire BAM exceeds 17 GB.

## Upstream proper-pair filtering

Use `fragments --require-proper-pair` to require the SAM 0x2 flag on both
mates in addition to the selected ATAC geometry. This switch is compatible
with aligner and `kira-bam fixmate` output. The flag reflects the upstream
tool's policy and can differ across libraries or tool versions. Keep
`--pair-geometry` explicit when making comparisons across them.

The `proper_pair_flag_filtered_pairs` report metric counts pairs with
eligible aligned geometry and one or more missing proper-pair flags. Geometry
checks run first, so an outward pair with both flags still increments the
outward counter. The default geometry-based behavior remains unchanged.
