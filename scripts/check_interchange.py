"""Verify kira-atac annotated exchange using AnnData, SciPy, and h5py."""

import argparse
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory

import anndata as ad
import h5py
import numpy as np
from scipy.io import mmread
from scipy.sparse import load_npz


def verify_layers(root, convert, run):
    root.joinpath("fragments.tsv").write_text(
        "chr1\t0\t2\t001-1\t1\nchr1\t10\t12\t003-1\t1\n"
        "chr2\t1\t2\t002-1\t1\nchr1\t0\t12\t003-1\t1\n",
        encoding="utf-8",
    )
    root.joinpath("peaks.bed").write_text("chr1\t10\t12\nchr1\t0\t2\n", encoding="utf-8")
    run("import-fragments", "--input", "fragments.tsv", "--output", "data.katac",
        "--coordinates", "tn5-adjusted", "--sample", "s1", "--library", "l1", "--reference", "reference")
    run("matrix", "--input", "data.katac", "--type", "peaks", "--features", "peaks.bed",
        "--counting", "insertion", "--deduplication", "collapsed", "--out", "counts")
    run("tfidf", "--input", "counts", "--out", "normalized")
    root.joinpath("obs.tsv").write_text(
        "barcode\tsample_id\tfrip\n002-1\ts2\t0\n003-1\ts3\t0.75\n001-1\ts1\t1\n", encoding="utf-8"
    )
    run("lsi", "--input", "normalized", "--components", "1", "--out", "lsi")
    def component(path):
        return np.loadtxt(root / "lsi" / path, delimiter="\t", skiprows=1, usecols=1)
    embeddings, loadings = component("embeddings.tsv"), component("loadings.tsv")
    expected = np.array([[0, 2], [0, 0], [3, 1]], dtype=np.uint64)
    norm = mmread(root / "normalized/matrix.mtx.gz", spmatrix=False).toarray().T
    for fmt, reader in [("h5ad", ad.read_h5ad), ("zarr", ad.read_zarr)]:
        name = f"result.{fmt}"
        extra = ("--obs", "obs.tsv", "--lsi", "lsi", "--tfidf", "normalized")
        convert("kira-mex", fmt, "counts", name, *extra)
        result = reader(root / name)
        assert result.obs_names.tolist() == ["001-1", "002-1", "003-1"]
        assert result.var_names.tolist() == ["chr1:10-12", "chr1:0-2"]
        assert result.obs["sample_id"].tolist() == ["s1", "s2", "s3"]
        assert result.obs["frip"].tolist() == ["1", "0", "0.75"]
        assert result.obs["library_id"].tolist() == ["l1", "l1", "l1"]
        assert result.var["start"].tolist() == [10, 0]
        assert result.var["end"].tolist() == [12, 2]
        assert result.layers["counts"].dtype == np.uint64
        np.testing.assert_array_equal(result.layers["counts"].toarray(), expected)
        np.testing.assert_array_equal(result.layers["tfidf"].toarray(), norm)
        np.testing.assert_array_equal(result.X.toarray(), norm)
        np.testing.assert_array_equal(result.obsm["X_lsi"].ravel(), embeddings)
        np.testing.assert_array_equal(result.varm["LSI"].ravel(), loadings)
        assert json.loads(result.uns["kira_atac_counts"])["provenance"]["counting"] == "insertion"
        reimport = f"{fmt}-reimport"
        convert(fmt, "kira-mex", name, reimport)
        restored = mmread(root / reimport / "matrix.mtx.gz", spmatrix=False).toarray()
        np.testing.assert_array_equal(restored, expected.T)
        assert root.joinpath(reimport, "matrix_metadata.json").read_bytes() == root.joinpath(
            "counts/matrix_metadata.json"
        ).read_bytes()
        convert(fmt, "kira-mex", name, f"{fmt}-wrong-state", "--use-x", ok=False)
        assert not root.joinpath(f"{fmt}-wrong-state").exists()
        print(f"{fmt} verified ordered axes, u64 counts, TF-IDF, QC, LSI and provenance")

    convert("kira-mex", "10x-h5", "counts", "export.h5")
    with h5py.File(root / "export.h5") as output:
        group = output["matrix"]
        assert group["shape"].dtype == np.uint64
        for field in ["indices", "indptr", "data"]:
            assert group[field].dtype == np.uint32
        np.testing.assert_array_equal(group["shape"], [2, 3])
        np.testing.assert_array_equal(group["data"], [2, 3, 1])
        np.testing.assert_array_equal(group["indptr"], [0, 1, 1, 3])
        assert group["features/feature_type"].asstr()[:].tolist() == ["Peaks", "Peaks"]
    convert("10x-h5", "kira-mex", "export.h5", "reimport-10x")
    np.testing.assert_array_equal(
        mmread(root / "reimport-10x/matrix.mtx.gz", spmatrix=False).toarray(), expected.T
    )
    with h5py.File(root / "multiome.h5", "w") as handle:
        group = handle.create_group("matrix")
        group["shape"] = np.array([3, 3], dtype=np.uint64)
        group["data"] = np.array([11, 19, 13, 23], dtype=np.uint32)
        group["indices"] = np.array([0, 1, 1, 2], dtype=np.uint32)
        group["indptr"] = np.array([0, 2, 3, 4], dtype=np.uint32)
        group["barcodes"] = np.array(["003-1", "001-1", "002-1"], dtype="S")
        annotation = group.create_group("features")
        annotation["id"] = np.array(["chr2:4-9", "ENSG001", "chr1:2-3"], dtype="S")
        annotation["feature_type"] = np.array(["Peaks", "Gene Expression", "Peaks"], dtype="S")
    convert("10x-h5", "kira-mex", "multiome.h5", "atac-only")
    np.testing.assert_array_equal(
        mmread(root / "atac-only/matrix.mtx.gz", spmatrix=False).toarray(), [[11, 0, 0], [0, 0, 23]]
    )
    with gzip.open(root / "atac-only/barcodes.tsv.gz", "rt", encoding="utf-8") as file:
        assert file.read().splitlines() == ["003-1", "001-1", "002-1"]
    print("10x HDF5 verified named CSC round trip and RNA-only barcode preservation")


def verify_mixed_axes(root, convert):
    import pandas as pd
    from scipy.sparse import csr_matrix

    matrix = csr_matrix(np.array([[7, 0], [11, 3]], dtype=np.int32))
    var = pd.DataFrame({"feature_type": ["Gene Expression", "Peaks"],
                        "contig": pd.Categorical([None, "chr1"]),
                        "start": [-1, 10], "end": [-1, 15]}, index=["gene", "peak"])
    data = ad.AnnData(X=matrix, obs=pd.DataFrame(index=["rna-only", "mixed"]), var=var)
    data.layers["counts"] = matrix.copy()
    data.write_h5ad(root / "mixed.h5ad")
    convert("h5ad", "kira-mex", "mixed.h5ad", "mixed-counts")
    np.testing.assert_array_equal(
        mmread(root / "mixed-counts/matrix.mtx.gz", spmatrix=False).toarray(), [[0, 3]]
    )
    print("Mixed AnnData retained RNA-only cells and ignored missing RNA coordinates")


def verify_large_counts(root, convert):
    counts = np.array([[0, 1 << 53, (1 << 53) + 1], [0, 7, 0]], dtype=np.uint64)
    root.joinpath("large.mtx").write_text(
        "%%MatrixMarket matrix coordinate integer general\n2 3 3\n"
        "1 2 9007199254740992\n2 2 7\n1 3 9007199254740993\n",
        encoding="utf-8",
    )
    root.joinpath("barcodes.tsv").write_text("001-1\n002-1\n003-1\n", encoding="utf-8")
    convert("matrix-market", "kira-mex", "large.mtx", "large", "--barcodes", "barcodes.tsv",
            "--features", "peaks.bed")
    convert("kira-mex", "npz", "large", "large.npz")
    convert("kira-mex", "h5ad", "large", "large.h5ad")
    for matrix in [load_npz(root / "large.npz"), ad.read_h5ad(root / "large.h5ad").layers["counts"].T]:
        assert matrix.dtype == np.uint64
        np.testing.assert_array_equal(matrix.toarray(), counts)
    convert("h5ad", "kira-mex", "large.h5ad", "large-restored")
    expected_text = (root / "large.mtx").read_text(encoding="utf-8")
    with gzip.open(root / "large-restored/matrix.mtx.gz", "rt", encoding="utf-8") as file:
        assert file.read() == expected_text
    print("AnnData H5AD and SciPy NPZ preserved adjacent counts at 2^53 and 2^53+1")


def verify_public_pbmc(root, archive, convert, run):
    """Use the ordered vendor count matrix as an independent sparse oracle."""
    source = root / "pbmc-original"
    source.mkdir()
    with tarfile.open(archive, "r:gz") as fixture:
        for name in ["matrix.mtx", "peaks.bed", "barcodes.tsv"]:
            data = fixture.extractfile(f"filtered_peak_bc_matrix/{name}")
            with data, (source / name).open("wb") as output:
                shutil.copyfileobj(data, output)
    expected = mmread(source / "matrix.mtx", spmatrix=False).tocsr()
    expected.sort_indices()
    barcodes = (source / "barcodes.tsv").read_text(encoding="utf-8").splitlines()
    bed = [line.split("\t")[:3] for line in (source / "peaks.bed").read_text(encoding="utf-8").splitlines()]
    ids = [f"{chrom}:{start}-{end}" for chrom, start, end in bed]
    run("import-matrix", "--input", source, "--out", "pbmc-counts", "--format", "10x-atac",
        "--sample", "pbmc500", "--library", "atac", "--reference", "GRCh38-2020-A")
    convert("kira-mex", "h5ad", "pbmc-counts", "pbmc.h5ad")
    data = ad.read_h5ad(root / "pbmc.h5ad")
    assert data.obs_names.tolist() == barcodes
    assert data.var_names.tolist() == ids
    assert data.var["contig"].tolist() == [row[0] for row in bed]
    assert data.var["start"].tolist() == [int(row[1]) for row in bed]
    assert data.var["end"].tolist() == [int(row[2]) for row in bed]
    counts = data.layers["counts"].T.tocsr()
    assert counts.dtype == np.uint64
    assert counts.nnz == expected.nnz
    assert (counts != expected).nnz == 0
    print(f"Public 10x PBMC H5AD verified {counts.shape[0]} peaks, "
          f"{counts.shape[1]} barcodes and {counts.nnz} exact named counts")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--pbmc-archive", type=Path)
    parser.add_argument("--native", action="store_true")
    args = parser.parse_args()
    executable = args.binary.resolve(strict=True)
    with TemporaryDirectory(prefix="kira-atac-interchange-") as directory:
        root = Path(directory)

        def run(*args, ok=True):
            result = subprocess.run([executable, *args], cwd=root, check=False, capture_output=True)
            assert (result.returncode == 0) == ok, (args, result.stderr.decode())

        def convert(source, target, input_, output, *options, ok=True):
            backend = (["--native", "--python", "no-python-available"]
                       if args.native and {source, target} & {"h5ad", "zarr"}
                       else ["--python", sys.executable])
            run("interchange", "--from", source, "--to", target, "--input", input_, "--out", output,
                *backend, *options, ok=ok)

        verify_layers(root, convert, run)
        verify_mixed_axes(root, convert)
        verify_large_counts(root, convert)
        if args.pbmc_archive:
            verify_public_pbmc(root, args.pbmc_archive, convert, run)


if __name__ == "__main__":
    main()
