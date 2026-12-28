# Recovery of external DNase hypersensitive sites

This comparison measures recovery of experimentally supported accessibility
sites using the six existing [matched-depth GSE178428 calls](GEO_DONOR_PEAKS.md).
Each donor contributed six million fragments selected before peak calling.
The calls used the same 500-base tested bins and a fixed fragment draw
per donor, with q ≤ 0.05. DNase I cleavage in separately collected human
peripheral blood cells supplies the positive reference. The reference assays
predate the ATAC series and were outside discovery and background calibration.

Use the hg19 Roadmap Epigenomics consolidated DNase-seq Hotspot v2
calls at FDR 1%. Retain separate reference sets for the three primary
blood cell populations. Roadmap metadata assigns each a composite epigenome.
Some samples are shared across composite epigenomes, so the three reference
sets do not represent three independent donor replicates.

| Reference | Primary blood cells | Autosomal sites | Gzip SHA-256 |
| --- | --- | ---: | --- |
| E029 | Monocytes | 100,369 | `47be745eab95b4d91efb8c6a9c7d4ac4b6500766543191da94d08de26316bd10` |
| E032 | B cells | 79,844 | `8abb3ce8d982526f0ebb5e2b50415b7f28c6cbf0ad09c42c6a03a8470e99dc83` |
| E034 | T cells | 78,948 | `48f19e276a7779675ae210694210b811f23db1827a8db47c1add7f1033849035` |

Sources

- [Roadmap primary data processing and hg19 assembly](https://egg2.wustl.edu/roadmap/web_portal/processed_data)
- [Roadmap Hotspot BED downloads](https://egg2.wustl.edu/roadmap/data/byFileType/peaks/consolidated/narrowPeak/)
- [E029 specimen metadata](https://www.ebi.ac.uk/epirr/epigenomes?page=2&project=NIH+Roadmap+Epigenomics)
- [E032 specimen metadata](https://www.ebi.ac.uk/epirr/epigenomes?page=6&project=NIH+Roadmap+Epigenomics)
- [E034 specimen metadata](https://www.ebi.ac.uk/epirr/epigenomes?project=NIH+Roadmap+Epigenomics)
- [GSE178428 study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178428)

## Reproduction

Download `E029-DNase.hotspot.fdr0.01.peaks.v2.bed.gz` and the same files
for E032 and E034 from the Roadmap index. Use the six tested-bin BED files
from the matched-depth calculation and the hg19 chromosome sizes.

```sh
python3 -B scripts/check_external_peak_recovery.py \
  --assembly hg19 --sizes hg19.chrom.sizes \
  --reference E029=E029-DNase.hotspot.fdr0.01.peaks.v2.bed.gz \
  --reference E032=E032-DNase.hotspot.fdr0.01.peaks.v2.bed.gz \
  --reference E034=E034-DNase.hotspot.fdr0.01.peaks.v2.bed.gz \
  --calls donor1_binomial=donor1-binomial.bed \
  --calls donor1_fixed=donor1-fixed.bed \
  --calls donor1_bounded=donor1-bounded.bed \
  --calls donor2_binomial=donor2-binomial.bed \
  --calls donor2_fixed=donor2-fixed.bed \
  --calls donor2_bounded=donor2-bounded.bed
python3 -B scripts/check_external_peak_fixture.py
```

The checker validates BED coordinates against the declared contig lengths
and requires a shared assembly. File provenance establishes the assembly
because chromosome names and bounds alone can fit multiple assemblies.
The denominator contains only chr1 to chr22 sites, excluding the X and
Y chromosomes to avoid sex and dosage differences between studies.
Each site is counted once for any positive-length overlap with an ATAC
bin. The more stringent midpoint calculation asks whether the base at
`(start + end) // 2` belongs to an ATAC bin. Base recovery uses the union
of positive loci to avoid counting shared reference bases twice.
The result also reports how many ATAC bins overlap an external site.
File digests pin the exact compared inputs. A coordinate-compression
calculation independently verified interval counts, midpoint counts,
shared bases and supported bins on all 18 real comparisons.

## Results

| ATAC donor | Background policy | Autosomal calls | E029 recovered | E032 recovered | E034 recovered |
| --- | --- | ---: | ---: | ---: | ---: |
| GSM5390933 | Binomial | 57,463 | 42,254 (42.10%) | 38,305 (47.97%) | 39,029 (49.44%) |
| GSM5390933 | Fixed rho 0.06 | 4,877 | 5,401 (5.38%) | 5,740 (7.19%) | 5,597 (7.09%) |
| GSM5390933 | Other donor bounds | 0 | 0 | 0 | 0 |
| GSM5390934 | Binomial | 57,027 | 40,975 (40.82%) | 38,957 (48.79%) | 39,576 (50.13%) |
| GSM5390934 | Fixed rho 0.06 | 4,963 | 5,461 (5.44%) | 5,884 (7.37%) | 5,740 (7.27%) |
| GSM5390934 | Other donor bounds | 2 | 1 | 1 | 1 |

Midpoint recovery ranged from 39.07% to 47.76% for the binomial background
and from 4.91% to 6.62% for fixed rho. The bounded analysis found one
midpoint per track in donor 2. All three overlaps came from the same ATAC
bin on chr11. The loss of externally measured accessibility under the
stricter backgrounds agrees with the loss of between-donor agreement in
absolute base pairs.

These results measure recovery of external positives for the selected
lineages. The assays use distinct enzymes, donors, cell mixtures and
processing. Accessible sites may be absent from one assay or restricted
to a cell population with a low contribution to the mixed PBMC signal.
The available reference has no experimentally verified set of closed
regions for these donors. Genomic precision, ATAC FDR and sensitivity
against all accessible sites in the assayed samples therefore remain
unmeasured.
