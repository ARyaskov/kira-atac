# ATAC validation with physical plate controls

Chen et al. profiled single mouse splenocyte nuclei in eleven indexed
plates. They sorted individual DAPI-positive events by FACS and kept
designated wells empty. The published analysis notebook lists the
exact empty well identifiers used for Supplementary Figure 3. This
experimental assignment precedes ATAC sequencing and QC. There are
3,631 intended single-nucleus wells and 17 deliberately empty wells.
The plates come from two mice and use one plate-based scATAC protocol.

- [Chen et al., plate-based scATAC sequencing](https://www.nature.com/articles/s41467-018-07771-0)
- [Supplementary methods and Figure 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC6297232.1/41467_2018_7771_MOESM1_ESM.pdf)
- [Author notebook with the empty well assignments](https://github.com/dbrg77/plate_scATAC-seq/blob/81a158b5386755b02e38042abadf2840b1add4a8/1.mSp_exploratory_analysis.ipynb)
- [ArrayExpress study E-MTAB-6714](https://www.ebi.ac.uk/biostudies/ArrayExpress/studies/E-MTAB-6714)

The input depth table counts mapped nuclear reads after quality and
duplicate filtering, divided by two. These are the study's nuclear
read-pair equivalents reported as unique fragments. The study applies
a proper-pair flag and MAPQ filter to individual read records. The
adapter preserves the study's depth unit. Direct KIRA fragment
reconstruction has its own geometry and grouping rules. The author
FRiP file measures overlapping aligned reads, so it cannot supply
fragment-body overlap counts.

- [Pinned author depth table](https://raw.githubusercontent.com/dbrg77/plate_scATAC-seq/81a158b5386755b02e38042abadf2840b1add4a8/mSp_scATAC-seq/qc_metrics/uniq_nuc_frags.txt)
- [Pinned author depth calculation](https://github.com/dbrg77/plate_scATAC-seq/blob/81a158b5386755b02e38042abadf2840b1add4a8/mSp_scATAC-seq/scripts/get_ufrags_mt.sh)
- [Pinned read-level FRiP calculation](https://github.com/dbrg77/plate_scATAC-seq/blob/81a158b5386755b02e38042abadf2840b1add4a8/mSp_scATAC-seq/scripts/get_frip.sh)

## Reproduce the join

Download the SDRF and author depth table as local files, then run

```sh
python3 -B scripts/check_independent_atac_plates.py \
  E-MTAB-6714.sdrf.txt uniq_nuc_frags.txt > physical-wells.tsv
python3 -B scripts/check_independent_atac_plates_fixture.py
```

The SHA-256 values for the checked input pair and output, in that order,
are

```text
fef0d03a1fad272248e8a8369db66c294a25b7df58f086c3e0494ad2b9cb8fd9  E-MTAB-6714.sdrf.txt
601d4223fbbbabbc4622fcdce807485fc1a34f49ebc0c908e034ec1c4ee0f62b  uniq_nuc_frags.txt
9afeb85e5ef0725b7669e0bb6e2e9f504658bf3dbdaa3a8685e213a677afff28  physical-wells.tsv
```

Both read mates must agree on a distinct ENA run per well. All expected
wells and depth values must be present, and both inputs are joined by
well identifier. The fixture exercises reordered depth rows, incorrect
mate identity, unknown and repeated wells, and nonintegral depth. The
plate layout alone supplies the output label. A failed ATAC quality
check still counts in the positive denominator when a single nucleus
had been assigned to that well.

## Scope of the ex vivo control panel

A sorted event establishes intended loading. Delivery failure and
multiplets can occur. This dataset lacks independent microscopy after
loading. It measures recovery of wells assigned to a nucleus during FACS
and rejection of physically empty plate wells. Empty wells carried
17–326 nuclear read-pair equivalents. There are too few empty wells to
establish a low deployment false positive rate, and wells on the same
plate can share contamination. Plate-based background also differs from
ambient chromatin captured in droplets. Comparable experimental labels
for occupied and empty partitions are still needed to calibrate
droplet-based ATAC or rare subtypes.

A second study reported empty control wells for scCAT-seq. Its Supplementary
Data 1 contains 74 retained K562 wells and lacks explicit empty well IDs
and fragment-in-peak counts. It therefore does not enter this panel.
[Liu et al., scCAT-seq](https://www.nature.com/articles/s41467-018-08205-7)
