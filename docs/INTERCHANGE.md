# ATAC matrix exchange

`interchange` converts between a KIRA Peaks MEX bundle and one external
format. The input MEX contains raw integer counts with a peak row axis and
barcode column axis. Output paths must be new.

## Standalone sparse formats

`matrix-market` and `npz` use the published `kira-matrix-io` codecs through
`kira-matrix`. They retain the features-by-barcodes orientation and exact
unsigned counts. NPZ uses SciPy's sparse format. Matrix Market uses the
general coordinate integer field, with gzip output when the filename ends
in `.gz`.

```sh
kira-atac interchange --from kira-mex --to npz --input peaks.mex --out peaks.npz
kira-atac interchange --from npz --to kira-mex --input peaks.npz \
  --features ordered_peaks.bed --barcodes ordered_barcodes.tsv --out restored.mex
```

Standalone imports require original-order feature intervals (including
IDs in BED column four) and a one-barcode-per-line file. Either sidecar
can be gzipped. Standalone files hold only the numeric array. Imported
standalone MEX records unknown count provenance. Preserve the original
sidecars and matrix manifest for provenance-sensitive analyses.

## AnnData H5AD and Zarr

For the default backend, supply an existing Python environment with AnnData, NumPy, SciPy, pandas,
h5py and Zarr through `--python`. Tested versions are AnnData 0.14.0,
SciPy 1.18.1, h5py 3.16.0 and Zarr 3.5.0. The Rust binary embeds the
adapter. Raw and normalized sparse arrays cross the process boundary
through a bounded binary pipe. The adapter validates dimensions before
reading array payloads. Ordered axes and provenance use JSON sidecars.
The requested external file is staged next to its destination.

```sh
kira-atac interchange --from kira-mex --to h5ad --input peaks.mex \
  --tfidf normalized.mex --obs qc/cells.tsv --lsi lsi --out dataset.h5ad
kira-atac interchange --from h5ad --to kira-mex --input dataset.h5ad --out counts.mex
```

| AnnData location | Content |
| --- | --- |
| `X` | TF-IDF if supplied, otherwise counts |
| `layers/counts` | Observations-by-peaks CSR with unsigned 64-bit counts |
| `layers/tfidf` | Optional normalized values from the same ordered axes and count provenance |
| `obs` | Barcode index with optional keyed sample and QC columns |
| `var` | Peak ID index with `contig`, `start`, `end` and `feature_type` |
| `obsm/X_lsi` | Optional embeddings, joined by barcode |
| `varm/LSI` | Optional loadings, joined by peak ID |
| `uns/kira_atac_counts` | Raw-count manifest JSON string when supplied |
| `uns/kira_atac_tfidf` and `uns/kira_atac_tfidf_parameters` | Optional normalization manifest and fitted parameters |

When attaching TF-IDF, the exporter checks the digest of the exact ordered
counts used in the transformation. KIRA LSI exports include
`lsi_metadata.json`, which binds their embedding and loading tables to the
count matrix and, where applicable, the normalized input. Regenerate old
TF-IDF and LSI outputs to produce these records before attaching them.
The AnnData file records the LSI manifest in `uns/kira_atac_lsi`.

QC columns from TSV are stored as strings. BED coordinates are zero-based
and half-open. Observations and variables preserve input order. KIRA
axis hashes guard metadata on count import. AnnData import extracts the
raw `counts` layer and selects Peaks when feature types are present.
Use `--use-x` only for an independently identified raw integer `X`.
The adapter rejects float counts. AnnData import requires numeric bounds
and contigs in `var` or explicit Peaks feature types with
`contig:start-end` feature IDs. The returned MEX is the raw ATAC counts
bundle. Keep the source AnnData for its other layers, assays or annotations.

## 10x feature-barcode HDF5

Use `--from 10x-h5` to import the Peaks rows of a modern 10x HDF5
matrix while retaining its entire barcode axis, including RNA-only
barcodes with empty ATAC columns in ARC. Peak IDs provide the half-open
coordinates. Import does not change the supplied matrix values.

Export `--to 10x-h5` writes the CSC `matrix` group with `Peaks` feature
types. It requires provenance identifying unweighted insertion counts,
a reference label, `contig:start-end` peak IDs, and values and sparse
indices supported by the 10x unsigned 32-bit fields. KIRA provenance is
an additional group attribute consumed on re-import.

## Resource limits

Default conversion limits are one hundred million entries and ten million
observations or features per axis. Raise `--max-entries` and
`--max-axis` for a larger working set. NPZ additionally inherits
`kira-matrix-io` archive and decompression limits. AnnData exchange
materializes the requested sparse matrix and its two axes. It is suited
to the available working memory. H5AD and Zarr preserve barcodes without counts as empty observations.

[AnnData file format](https://anndata.scverse.org/en/stable/fileformat-prose.html)
and [10x HDF5 feature-barcode specification](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/analysis/outputs/outputs-h5-matrices).

Run the separate consumer check with the same AnnData environment.
The result verifies serialized layers and names using AnnData, SciPy
and h5py, including adjacent integers above the exact binary64 range.

```sh
python scripts/check_interchange.py target/debug/kira-atac
```

## Downstream KIRA counts check

Use the `kira-scg` layer commands with `source_layer: "counts"` and
`feature_type: "Peaks"` when consuming a peak-only H5AD file. This selects
the raw ATAC layer even if the AnnData `X` slot holds TF-IDF. An SCG layer
export contains a Matrix Market array and axis labels. Keep the original
peak BED and AnnData manifest alongside it when converting the counts
back to KIRA MEX.

```sh
python scripts/check_scg_interop.py target/debug/kira-atac /path/to/kira-scg
```

Add `--native` to test the Rust writer. The consumer must be built with HDF5 support. This check compares every
named integer value in a nonsquare matrix, including adjacent values
around the binary64 precision limit and an empty barcode column.

## Native sparse AnnData

Build with `cargo build --features native-anndata` and pass `--native` on
each H5AD or Zarr conversion. This path uses the published kira-matrix
sparse codecs and HDF5 metadata APIs without starting Python. Canonical
CSR or CSC integer counts are required. The default bridge remains
available for other supported encodings. ATAC feature columns become
AnnData variables and barcodes become observations. A mixed assay keeps
only Peaks, including cells with zero peak counts.

Zarr conversion uses an intermediate H5AD file. The selected sparse slot
is checked before transcoding. Axis and entry limits do not bound the
size of other layers, strings or annotations. Reserve scratch space for
the complete store. X and its corresponding layer are separate datasets
to avoid aliases across storage formats.

Run `python3 scripts/check_interchange.py target/debug/kira-atac --native`
in an AnnData environment for independent readback.

## Shared cache export

`interchange --from kira-mex --to shared-cache --input counts --out bundle`
writes `atac.kira-organelle.bin` for the published kira-shared-sc-cache
0.3.0 reader. Both the feature ID table and the display names carry the
ordered peak identifiers. Each feature has type `Peaks`. Read
`assay.json`, `peaks.bed` and `matrix_metadata.json` alongside it. Using
these rows as gene expression would be incorrect. The explicit prefix
prevents RNA auto-discovery by basename. Counts above the unsigned 32-bit
limit fail before publication. Empty columns are retained.
