# ArchR Arrow workflow comparison

Run the synthetic fixture against the KIRA binary in an environment with
ArchR, GenomicRanges, bgzip and tabix.

    python3 scripts/check_archr_workflow.py target/debug/kira-atac

The verified environment used R 4.6.2 and compiled the official ArchR
v1.0.3 tag at commit eda96f593dc5b57c9f23fcc00419e6f74cf66e55.
The installation used the released R, compiled code, package resources
and help files. The fixture supplies its own genome and gene annotations.
No downloaded BSgenome or built-in gene annotation is required.

Both tools ingest the same 27 fragment rows under their respective public
entry points. ArchR creates HDF5 Arrow data with a GeneScoreMatrix,
constructs an ArchR project, and reads TSS scores and a named score matrix.
KIRA imports the fragment table and runs QC with the ArchR TSS profile and
gene activity with the gene body region. The TSS scores agree at all three
barcodes with the default windows and ArchR precision. The matching
scores are 0.594, 0.198, and 0.396 for A-1, B-1, and C-1. The fixture
includes flank counts below and above the ArchR density floor.

| Barcode | KIRA gene A body | ArchR gene A score | KIRA gene B body | ArchR gene B score |
| --- | ---: | ---: | ---: | ---: |
| A-1 | 3 | 10000.000 | 0 | 0.000 |
| B-1 | 0 | 4457.850 | 2 | 5542.150 |
| C-1 | 1 | 4565.036 | 1 | 5434.964 |

KIRA's fragment units and ArchR's normalized GeneScoreMatrix units
differ by construction. Both methods identify the intended top gene
for cells A-1 and B-1. ArchR gives B-1 a positive score for gene A
because its 500-base tile containing the gene A flank cuts overlaps the
extended gene region. KIRA counts zero fragments inside gene A for this
cell. Both methods give C-1 positive activity for the two genes.
Gene widths differ in the fixture to make the denominator used by
ArchR's inverse-width weighting nonzero.

The workflow covers one synthetic library. TSS equality in this fixture
and the GeneScore differences exercise the documented contracts.
Biological suitability and rank agreement across broader annotation
sets require separate evidence.

- [ArchR v1.0.3 release](https://github.com/GreenleafLab/ArchR/releases/tag/v1.0.3)
- [ArchR GeneScoreMatrix](https://www.archrproject.com/reference/addGeneScoreMatrix.html)
