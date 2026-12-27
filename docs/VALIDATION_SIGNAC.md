# Signac TSS enrichment and gene activity comparison

Run the fixture with Rscript, Signac, SeuratObject, GenomicRanges,
Matrix, bgzip, and tabix available.

    python3 scripts/check_signac_metrics.py target/debug/kira-atac

Signac 1.17.1 in R 4.6.2 constructed a Seurat object from an indexed
fragment table, using three barcode IDs in a different order from
KIRA. The fixture exercises both TSS strands, center and flank cuts,
and a cell with zero flank counts. It invokes Signac's public
TSSEnrichment with its documented fast settings. The absolute score
difference was at most 4.44e-16. A second invocation on the Signac
subset A-1 and B-1 agrees with KIRA's explicit two-cell imputation
cohort and exercises changing the zero-flank score.

The same object was passed to Signac GeneActivity with a 300 bp
upstream extension and to the KIRA integer gene activity command.
The complete matrix agreed, including reverse strand promoter counts
and empty gene-barcode combinations.

| Gene | A-1 | B-1 | C-1 |
| --- | ---: | ---: | ---: |
| GENE_A | 3 | 1 | 0 |
| GENE_B | 0 | 1 | 3 |

The assay uses a synthetic two-gene annotation and unit fragment
support. Cuts sit away from the tested window boundaries, and all
windows lie inside one reference contig. This fixture tests executable
Signac contracts for the common fragment and annotation convention.
Weighted KIRA activity, real donor cohorts, and the ArchR workflow
require separate comparisons.

- [Signac TSSEnrichment](https://stuartlab.org/signac/reference/tssenrichment)
- [Signac GeneActivity](https://stuartlab.org/signac/reference/geneactivity)
