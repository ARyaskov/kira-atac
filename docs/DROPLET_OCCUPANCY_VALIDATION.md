# Independently indexed droplet controls

Use the checker to compare frozen cell calls with independently observed
droplet occupancy. An experimental panel should include individually
indexed empty droplets, occupied droplets, and an unknown label for
ambiguous observations. A positive read count, an expected loading rate,
or the absence of an orthogonal tag cannot establish occupancy.
Record rare cell types with independent labels before examining ATAC
selection. For example, use a linked experimental annotation from
sorting or imaging. Keep each assay library and donor separate.

Supply one holdout library. Both input tables are tab-separated and may
be gzip compressed. Identifiers are joined by library and barcode.
Count fragments once and use the same peak union and counting units
used to train the model. Explicit zero rows are required for labelled
droplets with verified zero fragments. Missing rows are rejected.
Count rows lacking an experimental label are recorded as unknown.

```text
library  barcode  fragments  fragments_in_peaks
library  barcode  occupancy  cell_type
```

The first line describes the count table header. The second describes
the label table header. For `--evidence observed-occupancy`, use
`occupied`, `empty` or `unknown`. Use `NA` for an unavailable cell
type. For `--evidence protein-proxy`, use `tag-supported` or `unknown`.
The checker requires occupied and empty controls for observed occupancy.
It accepts protein-supported positives only in proxy mode.

```sh
python -B scripts/check_droplet_occupancy.py target/debug/kira-atac \
  counts.tsv.gz occupancy.tsv.gz model.json --library holdout \
  --evidence observed-occupancy --source 'experimental accession'
python -B scripts/test_droplet_occupancy.py target/debug/kira-atac
```

The checker verifies the published CLI decisions against exact integer
thresholds and reports sensitivity by depth and cell type. Zero-depth
positives contribute to overall sensitivity and count as missed.
Empty control rates are reported both for all labelled empties and
for the subset with a positive ATAC count. No denominator is imputed
when a group is absent. Confidence intervals are pointwise 95%
Clopper-Pearson intervals conditional on a library and sampling model.
They assume independent binomial observations. Shared libraries,
multiple bead barcodes, and dependent capture may make them too narrow.
They do not estimate FDR at deployment.

## Published protein-tag challenge

Fiskin et al. profiled an experimental mixture of human PBMCs and
HEK293T cells with PHAGE-ATAC. The protein counts come from a distinct
sequencing library. Their experimental design and analysis link the
anti-GFP tags NB19 and NB44 to GFP on the engineered cells, NB17 to
CD4, and NB25 to CD8.

Use the [PHAGE-ATAC paper](https://www.nature.com/articles/s41587-021-01065-5),
the [GEO mixture subseries](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE172920)
and the pinned [author tag analysis](https://github.com/evgenijfiskin/phage-atac/tree/d68aea69f54acf886910f100ee5e6e4ccecf6b85/spike_mix/code).

Use the [published joined QC table](https://github.com/evgenijfiskin/phage-atac/blob/d68aea69f54acf886910f100ee5e6e4ccecf6b85/for_geo/out/SpikeMix_singlecell_counts.csv.gz)
as `spike.csv.gz` and the separately
[published protein count table](https://github.com/evgenijfiskin/phage-atac/blob/d68aea69f54acf886910f100ee5e6e4ccecf6b85/spike_mix/data/EF_PBMC_293_PH.kallisto.counts.tsv.gz)
as `phage.tsv.gz`. The author's merge fills missing ATAC counts with
zero for tag-only barcodes. The adapter checks chosen raw tag values
against their counterparts in the merged table and excludes the
`NO_BARCODE` aggregate. There were 559,924 barcode rows in the merged
table and 220,250 barcode rows in the separate tag counts. The SHA-256
digests of the two inputs, in order, are as follows.

```text
fdb9f41274acaa8aa6cc6b53171613767b0b83fe814b3e105d0c71205309189f
2a55445fe93ae826f521b53d32ede565c42db7c0eb150cd3a0e78a40bb32aa54
```

The initial gate requires at least 50 reads for both GFP tags or at
least 50 reads for one of CD4 and CD8. Every opposing tag must be
below 50 reads. This excludes conflicting high-count profiles.
Two stricter sensitivity checks increase the minimum ratio between
the lowest selected tag and highest opposing tag to five, and then
add a minimum of 500 reads. They use nested barcode sets. The two
additional settings were selected after the initial analysis.
No ATAC count, cluster, producer cell call or accessibility
feature enters the label assignment. Producer calls are reported as
descriptive diagnostics. Tags may be present in ambient material or
multiplets, and the library can miss tags from occupied droplets.
The groups are named by tag evidence. The GFP gate measures support for
a specific experimental spike, and CD4 and CD8 gates do not establish
a unique cell type.

Use the original full-depth frozen model from an RNA-labelled Multiome
training library. It requires 500 fragments overlapping peaks and no
minimum FRiP. The PHAGE-ATAC analysis uses `passed_filters` and
`peak_region_fragments` from the author's table. The two studies used
different chemistries and peak sets. The benchmark therefore measures
transfer to a different experimental protocol. Each rule's CLI decisions
remain the same regardless of which labelled barcodes are scored.

```sh
python -B scripts/prepare_phage_droplet_labels.py spike.csv.gz phage.tsv.gz \
  counts.tsv labels.tsv --minimum-tag-count 50 --minimum-tag-ratio 1
python -B scripts/check_droplet_occupancy.py target/debug/kira-atac \
  counts.tsv labels.tsv model.json --library GSE172920-SpikeMix \
  --evidence protein-proxy --source GSE172920
```

For the additional gates, use new count and label output paths and
arguments `--minimum-tag-count 50 --minimum-tag-ratio 5` and
`--minimum-tag-count 500 --minimum-tag-ratio 5`.

| Minimum tag reads | Minimum tag ratio | Tagged barcodes retained | 95% interval | CD4-tag | CD8-tag | GFP spike |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 50 | 1 | 384 / 4,425 (8.68%) | 7.86% to 9.55% | 11 / 18 | 17 / 124 | 356 / 4,283 |
| 50 | 5 | 189 / 409 (46.21%) | 41.30% to 51.18% | 3 / 4 | 4 / 8 | 182 / 397 |
| 500 | 5 | 103 / 135 (76.30%) | 68.22% to 83.19% | 0 / 0 | 1 / 1 | 102 / 134 |

| ATAC fragments | 50 reads, ratio 1 | 50 reads, ratio 5 | 500 reads, ratio 5 |
| --- | ---: | ---: | ---: |
| 1 to 99 | 0 / 42 | 0 / 10 | 0 / 0 |
| 100 to 999 | 2 / 3,947 | 1 / 190 | 0 / 18 |
| 1,000 to 9,999 | 245 / 299 | 114 / 135 | 61 / 75 |
| 10,000 or more | 137 / 137 | 74 / 74 | 42 / 42 |

There were no zero-depth positives at these tag gates. At stronger
tag gates the share of barcodes at higher ATAC depth also increased.
A higher recovery fraction therefore does not establish a cleaner
protein reference or better retention at a fixed depth. Even at the
strongest gate no positive barcode below 1,000 fragments passed. The
small non-GFP groups have insufficient precision to measure recovery
for rare cell types. An appropriate next biological test needs
prespecified and independently verified labels for occupied and
physically empty droplets across donors and chemistries.

The published PHAGE-ATAC inputs support an orthogonal positive challenge
without matching optical occupancy. The 10x Multiome empty-droplet
benchmark described by [EmptyDropsMultiome](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03259-x)
uses producer assignments and simulated empties. The
[physical plate controls](INDEPENDENT_ATAC_LABELS.md) address a different
capture protocol. These experiments do not supply physical droplet
labels or independent rare cell type labels for this validation.
