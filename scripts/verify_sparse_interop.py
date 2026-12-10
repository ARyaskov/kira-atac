"""Check integer/real Matrix Market and LSI with installed SciPy and NumPy."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import gzip
import subprocess

import numpy as np
import scipy
from scipy.io import mmread

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--binary", type=Path, default=Path("target/debug/kira-atac"))
executable = parser.parse_args().binary.resolve(strict=True)
counts = np.array([
    [3, 1, 0, 5],
    [0, 1, 0, 2],
    [1, 0, 0, 2],
    [0, 2, 0, 0],
    [0, 0, 0, 1],
], dtype=np.int64)

with TemporaryDirectory(prefix="kira-atac-scipy-") as tmp:
    work = Path(tmp)
    fragments = work / "fragments.tsv"
    peaks = work / "peaks.bed"
    peaks.write_text("".join(f"chrT\t{r * 10}\t{r * 10 + 2}\tpeak{r}\n" for r in range(5)))
    lines = [f"chrT\t{r * 10}\t{r * 10 + 1}\tcell{c}\t{count}\n"
             for (r, c), count in np.ndenumerate(counts) if count > 0]
    lines.append("chrT\t60\t61\tcell2\t2\n")
    fragments.write_text("".join(lines))

    def run(*args):
        subprocess.run([executable, *args], cwd=work, check=True)

    run("import-fragments", "--input", "fragments.tsv", "--output", "input.katac",
        "--sample", "sampleA", "--library", "libraryA", "--reference", "test",
        "--coordinates", "tn5-adjusted")
    run("matrix", "--input", "input.katac", "--type", "peaks", "--features", "peaks.bed",
        "--weight-by-support", "--out", "raw")
    run("tfidf", "--input", "raw", "--method", "signac-1", "--out", "normalized")
    run("lsi", "--input", "normalized", "--components", "2", "--tolerance", "1e-10",
        "--out", "lsi")

    raw = mmread(work / "raw" / "matrix.mtx.gz").toarray()
    np.testing.assert_array_equal(counts, raw)
    with gzip.open(work / "raw" / "barcodes.tsv.gz", "rt") as file:
        assert file.read().splitlines() == ["cell0", "cell1", "cell2", "cell3"]
    tf = counts / np.maximum(counts.sum(axis=0), 1)
    idf = counts.shape[1] / counts.sum(axis=1)
    expected = np.log1p(10000.0 * tf * idf[:, None])
    exported = mmread(work / "normalized" / "matrix.mtx.gz").toarray()
    np.testing.assert_allclose(exported, expected, rtol=1e-14, atol=1e-14)

    u, s, _ = np.linalg.svd(expected, full_matrices=False)
    with open(work / "lsi" / "singular_values.tsv") as file:
        actual_s = [float(row["singular_value"]) for row in csv.DictReader(file, delimiter="\t")]
    np.testing.assert_allclose(actual_s, s[:2], rtol=1e-10, atol=1e-10)
    with open(work / "lsi" / "loadings.tsv") as file:
        loadings = list(csv.DictReader(file, delimiter="\t"))
    assert [row["feature_id"] for row in loadings] == [f"peak{r}" for r in range(5)]
    actual_u = np.array([[float(row["LSI1"]), float(row["LSI2"])] for row in loadings])
    np.testing.assert_allclose(actual_u @ actual_u.T, u[:, :2] @ u[:, :2].T, atol=1e-10)
    print(f"SciPy {scipy.__version__} read imported CLI integer and real MEX with named empty column. "
          f"NumPy {np.__version__} matched singular values {actual_s} and the top-two loading subspace.")
