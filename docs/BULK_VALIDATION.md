# Independent exact tests on bulk human PBMC ATAC counts

The [GSE69749](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69749)
series measured chromatin accessibility in PBMCs from 20 individuals,
with ten samples per recorded sex. GEO provides one BED count table per
merged sample. The study called peaks on pooled reads and counted
filtered alignments over those peaks on hg19. The test uses the
published values and interval identities without reprocessing reads.

The fixed panel takes the first four GEO accessions in each recorded-sex
group, sorted by accession within group. All selected samples share
9,947 chr1 intervals. The same peaks define the library totals and all
tested hypotheses. One column represents one independent donor. KIRA
receives the processed counts as a temporary legacy pseudobulk MEX and
joins sample metadata by accession. The recorded-sex contrast compares
M to F. The relabeling contrast alternates assignments within each
recorded-sex group, which gives two F and two M donors per artificial
group and keeps the counts fixed.

The independent Python calculation uses `math.log1p`, compensated
summation with `math.fsum`, and explicit combinations of four donors
from eight. It compares the absolute mean difference with all 70
permutations, counts numerical ties conservatively, and computes the
Benjamini-Hochberg adjustment separately. Expected results match by
peak ID.

| Contrast | Exact p and BH q matches | Maximum mean or effect error | p <= 0.05 | q <= 0.05 |
| --- | ---: | ---: | ---: | ---: |
| Recorded sex | 9,947 of 9,947 | 3.55e-15 | 193 | 0 |
| Balanced relabeling | 9,947 of 9,947 | 3.55e-15 | 214 | 0 |

Both contrasts had a minimum attainable p-value of 2/70. This
reproduces the exact calculation on real counts. The biological
comparison uses one cohort, eight donors, one chromosome and
no covariate adjustment. The balanced relabeling reduces association
with recorded sex by construction. Other sources of biological and
technical variation remain. Its nominal and adjusted counts are
descriptive and cannot establish power or FDR calibration.

## Reproduce

Download the [count archive](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE69nnn/GSE69749/suppl/GSE69749_RAW.tar)
and [sample series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE69nnn/GSE69749/matrix/GSE69749_series_matrix.txt.gz).
The checker verifies their full SHA-256 digests and uses Python standard
library modules.

```sh
python scripts/check_bulk.py target/debug/kira-atac \
  GSE69749_RAW.tar GSE69749_series_matrix.txt.gz
```
