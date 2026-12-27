"""Check exact ATAC counts and the named feature axis through kira-scg."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import anndata as ad
import numpy as np
from scipy.io import mmread


BARCODES = ["003-1", "001-1", "002-1"]
PEAKS = ["chr1:4-7", "chr2:1-3"]
COUNTS = [(1, 1, 2**53 + 1), (2, 1, 7), (2, 3, 2**53)]


def run(binary, root, *arguments):
    subprocess.run([binary, *arguments], cwd=root, check=True)


def verify(atac, scg, root, native=False):
    (root / "matrix.mtx").write_text(
        "%%MatrixMarket matrix coordinate integer general\n2 3 3\n"
        + "".join(f"{row} {column} {value}\n" for row, column, value in COUNTS),
        encoding="ascii",
    )
    beds = "chr1\t4\t7\tchr1:4-7\nchr2\t1\t3\tchr2:1-3\n"
    (root / "peaks.bed").write_text(beds, encoding="ascii")
    (root / "barcodes.tsv").write_text("\n".join(BARCODES) + "\n", encoding="ascii")
    run(atac, root, "interchange", "--from", "matrix-market", "--to", "kira-mex",
        "--input", "matrix.mtx", "--features", "peaks.bed", "--barcodes", "barcodes.tsv",
        "--out", "input-mex")
    run(atac, root, "interchange", "--from", "kira-mex", "--to", "h5ad",
        "--input", "input-mex", "--out", "atac.h5ad",
        *(["--native", "--python", "missing-python"] if native else ["--python", sys.executable]))
    h5ad = ad.read_h5ad(root / "atac.h5ad")
    assert h5ad.obs_names.tolist() == BARCODES and h5ad.var_names.tolist() == PEAKS
    assert h5ad.var["feature_type"].tolist() == ["Peaks"] * 2
    assert h5ad.layers["counts"].dtype == np.uint64

    # An independently ordered RNA assay must remain keyed by barcode.
    rna = root / "rna"
    rna.mkdir()
    (rna / "matrix.mtx").write_text(
        "%%MatrixMarket matrix coordinate integer general\n1 3 3\n1 1 31\n1 2 17\n1 3 23\n")
    (rna / "barcodes.tsv").write_text("002-1\n003-1\n001-1\n")
    (rna / "features.tsv").write_text("G1\tG1\tGene Expression\n")
    (root / "layers.json").write_text(json.dumps([{
        "assay": "RNA", "layer": "counts", "input": "rna",
        "feature_type": "Gene Expression",
    }, {
        "assay": "ATAC", "layer": "counts", "input": "atac.h5ad",
        "feature_type": "Peaks", "source_layer": "counts",
    }]), encoding="ascii")
    run(scg, root, "layers", "create", "--manifest", "layers.json", "--out", "exchange.scg")
    run(scg, root, "layers", "export", "--input", "exchange.scg",
        "--assay", "ATAC", "--layer", "counts", "--out", "downstream")
    run(scg, root, "layers", "export", "--input", "exchange.scg",
        "--assay", "RNA", "--layer", "counts", "--out", "rna-out")
    rna_names = (root / "rna-out/barcodes.tsv").read_text().splitlines()
    rna_counts = mmread(root / "rna-out/matrix.mtx", spmatrix=False).toarray().ravel()
    by_name = dict(zip(rna_names, rna_counts, strict=True))
    assert [by_name[key] for key in BARCODES] == [17, 23, 31]
    matrix = root / "downstream/matrix.mtx"
    assert matrix.read_text(encoding="ascii").splitlines()[0] == "%%MatrixMarket matrix coordinate integer general"
    actual = mmread(matrix, spmatrix=False).tocsc()
    assert tuple(actual.indptr) == (0, 2, 2, 3)
    assert tuple(actual.data) == tuple(value for _, _, value in COUNTS)
    np.testing.assert_array_equal(actual.toarray(), h5ad.layers["counts"].T.toarray())
    features = [line.split("\t") for line in (root / "downstream/features.tsv").read_text().splitlines()]
    assert [(row[0], row[2]) for row in features] == [(peak, "Peaks") for peak in PEAKS]
    assert (root / "downstream/barcodes.tsv").read_text().splitlines() == BARCODES
    run(atac, root, "interchange", "--from", "matrix-market", "--to", "kira-mex",
        "--input", "downstream/matrix.mtx", "--features", "peaks.bed",
        "--barcodes", "downstream/barcodes.tsv", "--out", "restored")
    restored = mmread(root / "restored/matrix.mtx.gz", spmatrix=False)
    np.testing.assert_array_equal(restored.toarray(), actual.toarray())
    print("ATAC H5AD through kira-scg preserved 2 peaks, 3 barcodes, and all 3 exact counts.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atac", type=Path)
    parser.add_argument("scg", type=Path)
    parser.add_argument("--native", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        verify(args.atac.resolve(strict=True), args.scg.resolve(strict=True), Path(directory), args.native)
