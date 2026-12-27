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
  The GEX feature fields are retained verbatim, with validated nonempty
  half-open TSS coordinates. ARC also uses an empty contig with `-1, -1`
  for genes without coordinates. A paired import records the checksum of its
  GEX files and refuses re-export if they are absent or altered.
  Peak-only analysis commands
  operate on the top-level counts and do not propagate the paired assay.

Producer profiles declare counts from collapsed, Tn5-adjusted fragments.
For reconstructed inputs use `--format multiome` and explicitly declare
`--deduplication`. This profile permits the complete GEX locus tuple
`NA NA NA` when coordinates are unavailable. Supply the actual sample,
library and reference. Declare `--barcode-state raw` or
`--barcode-state filtered` when known. Without a declaration or an
existing manifest the barcode state is unknown.

Export requires unweighted insertion counts from collapsed fragments
with adjusted coordinates and distinct intervals. KIRA exports a
`kira_tenx.json` file to preserve the profile, reference, barcode state,
paired assay status and a fingerprint of the data files. Keep it with the
export when re-importing. Exporting to 10x ATAC explicitly selects the
ATAC modality. Peak IDs in exported 10x MEX are derived from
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
This exercises paired data in the custom Multiome profile with an ARC layout. A producer-generated ARC
archive would additionally test original gene identifiers and loci.

```sh
python scripts/check_multiome.py target/debug/kira-atac pbmcMultiome.SeuratData/data
```

The ARC archive check reads the original vendor feature and barcode tables
and takes a bounded prefix of stored count entries. It preserves every
vendor feature row, including Gene Expression TSS loci, and the corresponding
barcodes in source order. It checks exact named entries after import and
export. This fixture checks vendor compatibility without making a claim
about peak calling or cell classification.

```sh
python scripts/check_arc_archive.py target/debug/kira-atac filtered_feature_bc_matrix.tar.gz
```

The original [Cell Ranger ARC 2.0.0 filtered MEX archive for
`pbmc_granulocyte_sorted_10k`](https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_granulocyte_sorted_10k/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.tar.gz)
has 180,488 feature rows. KIRA imported and re-exported all these feature
labels, 10 original barcodes referenced by the prefix, and all 100,000 counts
in the test. The round trip also preserved the 13 Gene Expression rows with
an empty contig and the vendor's missing TSS coordinates. The test selected a
prefix of stored entries and did not process the full matrix.
