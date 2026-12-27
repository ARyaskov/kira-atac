# Cell Ranger text profiles

Use `import-matrix` and `export-matrix` for 10x MEX. `matrix --format
kira-mex` writes the native KIRA bundle. The legacy alias `10x` still
means `kira-mex`. Choose an explicit producer profile for 10x files.

* [10x ATAC](https://www.10xgenomics.com/support/software/cell-ranger-atac/latest/analysis/outputs/feature-barcode-matrices)
  uses plain `matrix.mtx`, `barcodes.tsv` and BED3 `peaks.bed`.
* [10x ARC](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/analysis/outputs/feature-barcode-matrices)
  uses gzipped `matrix.mtx.gz`, `barcodes.tsv.gz` and six-field
  `features.tsv.gz`. Each peak name and ID must match its interval.
  `kira-scio` splits gene counts and peaks on the same cell axis, including
  RNA-only cells. Keep the `gex` directory inside the KIRA bundle for
  re-export. ARC writes genes first and preserves order within each assay.
  The GEX feature fields are retained verbatim. Peak-only analysis commands
  operate on the top-level counts and do not propagate the paired assay.

10x MEX import treats the input as producer counts from collapsed,
Tn5-adjusted fragments. Supply the actual sample, library and reference.
Export requires unweighted insertion counts from adjusted coordinates
and distinct intervals. Peak IDs in exported 10x MEX are derived from
coordinates. Keep the KIRA bundle for custom names and provenance.

The public filtered 10x PBMC matrix had 65,908 peaks, 484 cells and
4,093,269 stored counts. All entries, ordered barcodes and coordinates
matched after import and H5AD export. Use `--pbmc-archive` with
`scripts/check_interchange.py` to repeat that comparison.

The [Multiome regression](../scripts/check_multiome.py) reads the
`pbmc.rna.rda` and `pbmc.atac.rda` assays from pbmcMultiome.SeuratData
through R and Matrix. It checks barcode identity before combining the
first 256 cells and verifies the round trip in SciPy. The reconstructed
ARC input has 36,601 gene rows and 108,377 peaks. All 2,517,406 stored
counts, barcodes and feature labels matched after re-export. Peak
coordinates come from the ATAC row names. Gene names stand in for gene
IDs and the three unavailable gene locus fields are marked `NA`.
This exercises paired data in an ARC layout. A producer-generated ARC
archive would additionally test original gene identifiers and loci.

```sh
python scripts/check_multiome.py target/debug/kira-atac pbmcMultiome.SeuratData/data
```
