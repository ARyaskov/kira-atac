#!/usr/bin/env python3
"""Compare peak count TF-IDF with Signac and rank-four LSI with NumPy.

Use a small features-by-cells integer Matrix Market export. The Signac
atac_small peaks assay is a suitable input. Coordinate and barcode labels
are synthetic and exercise axis alignment during numerical comparison.
"""

import argparse
import csv
import gzip
from hashlib import file_digest
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy import __version__ as scipy_version
from scipy import sparse
from scipy.io import mminfo, mmread, mmwrite


RANK = 4
SCALE = 10_000.0
MAX_ELEMENTS = 1_000_000

SIGNAC_ORACLE = r"""
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 4L) {
  reference <- NULL
  for (definition in parse(file = args[[4]])) {
    if (is.call(definition) &&
        identical(definition[[1]], as.name("<-")) &&
        identical(definition[[2]], as.name("RunTFIDF.default")) &&
        is.call(definition[[3]]) &&
        identical(definition[[3]][[1]], as.name("function"))) {
      reference <- eval(definition[[3]])
      break
    }
  }
  stopifnot(is.function(reference))
} else {
  reference <- getFromNamespace("RunTFIDF.default", "Signac")
  message("Signac ", packageVersion("Signac"))
}
message("R ", getRversion(), ", Matrix ", packageVersion("Matrix"))
counts <- readMM(args[[1]])
for (method in 1:4) {
  transformed <- reference(
    object = counts,
    method = method,
    scale.factor = as.double(args[[3]]),
    verbose = FALSE
  )
  invisible(writeMM(transformed, file.path(args[[2]], paste0("signac-", method, ".mtx"))))
}
"""


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def read_counts(path):
    rows, columns, records, layout, field, symmetry = mminfo(path)
    if layout != "coordinate" or field != "integer" or symmetry != "general":
        raise ValueError("the source must declare coordinate integer general")
    if min(rows, columns) <= RANK or max(rows * columns, records) > MAX_ELEMENTS:
        raise ValueError(f"expected both dimensions above {RANK} and at most {MAX_ELEMENTS} elements")
    data = mmread(path).tocoo()
    if data.nnz == 0 or (data.data <= 0).any() or int(data.data.max()) > 2**53:
        raise ValueError("the source must have positive stored counts representable in float64")
    result = data.tocsc()
    if result.nnz != data.nnz:
        raise ValueError("the source contains repeated coordinates")
    return result


def write_mex(root, counts):
    mex = root / "input"
    mex.mkdir()
    source = root / "counts.mtx"
    mmwrite(source, counts, field="integer", symmetry="general")
    with source.open("rb") as plain, gzip.open(mex / "matrix.mtx.gz", "wb") as zipped:
        shutil.copyfileobj(plain, zipped)

    features = [f"peak-{row:04}" for row in range(counts.shape[0])]
    cells = [f"barcode-{col:04}" for col in range(counts.shape[1])]
    with gzip.open(mex / "barcodes.tsv.gz", "wt", encoding="ascii") as stream:
        stream.writelines(f"{cell}\n" for cell in cells)
    with gzip.open(mex / "features.tsv.gz", "wt", encoding="ascii") as stream:
        stream.writelines(f"{feature}\t{feature}\tPeaks\n" for feature in features)
    with (mex / "peaks.bed").open("w", encoding="ascii") as stream:
        stream.writelines(f"chrFixture\t{row * 10}\t{row * 10 + 5}\n" for row in range(len(features)))
    return mex, source, features, cells


def native_reference(counts):
    counts = counts.astype(np.float64)
    totals = np.asarray(counts.sum(axis=0)).ravel()
    inv_depth = np.divide(1, totals, out=np.zeros_like(totals), where=totals > 0)
    prevalence = np.bincount(counts.indices, minlength=counts.shape[0])
    idf = 1 + np.log((1 + counts.shape[1]) / (1 + prevalence))
    return (SCALE * counts.multiply(inv_depth[None, :]).multiply(idf[:, None])).toarray()


def read_gzip(path):
    with gzip.open(path, "rt", encoding="ascii") as stream:
        return stream.read().splitlines()


def compare_normalization(path, expected, features, cells):
    if read_gzip(path / "barcodes.tsv.gz") != cells:
        raise ValueError("normalization changed the barcode axis")
    if read_gzip(path / "features.tsv.gz") != [f"{name}\t{name}\tPeaks" for name in features]:
        raise ValueError("normalization changed the peak axis")
    data = mmread(path / "matrix.mtx.gz")
    if not sparse.issparse(data):
        raise ValueError("expected sparse TF-IDF output")
    observed = data.toarray()
    if not np.isfinite(observed).all() or not np.isfinite(expected).all():
        raise ValueError("TF-IDF comparison requires finite results on both sides")
    np.testing.assert_allclose(observed, expected, rtol=5e-12, atol=1e-13, equal_nan=False)
    print(f"{path.name}: max absolute error {np.max(np.abs(observed - expected)):.3g}")


def vector_panel(path, label, expected_ids):
    with path.open(newline="", encoding="ascii") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader)
        if header != [label, *(f"LSI{k}" for k in range(1, RANK + 1))]:
            raise ValueError(f"unexpected columns in {path.name}")
        rows = list(reader)
    if [row[0] for row in rows] != expected_ids:
        raise ValueError(f"unexpected axis identities in {path.name}")
    return np.asarray([[float(value) for value in row[1:]] for row in rows])


def read_rows(path):
    with path.open(newline="", encoding="ascii") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare_lsi(path, matrix, features, cells):
    reference_left, singular, reference_right_t = np.linalg.svd(matrix, full_matrices=False)
    if np.isclose(singular[RANK - 1], singular[RANK], rtol=1e-8, atol=0):
        raise ValueError("the reference spectrum has a tie across the rank boundary")
    records = read_rows(path / "singular_values.tsv")
    if [int(row["component"]) for row in records] != list(range(1, RANK + 1)):
        raise ValueError("unexpected singular value indices")
    actual_values = np.asarray([float(row["singular_value"]) for row in records])
    np.testing.assert_allclose(actual_values, singular[:RANK], rtol=2e-10, atol=0)
    diagnostics = read_rows(path / "diagnostics.tsv")
    if len(diagnostics) != 1 or diagnostics[0]["converged"] != "true":
        raise ValueError("LSI diagnostics did not report convergence")

    features_panel = vector_panel(path / "loadings.tsv", "feature_id", features)
    cells_panel = vector_panel(path / "embeddings.tsv", "barcode", cells) / actual_values
    maximum_projector_error = 0.0
    for panel, reference in [
        (features_panel, reference_left[:, :RANK]),
        (cells_panel, reference_right_t[:RANK].T),
    ]:
        np.testing.assert_allclose(panel.T @ panel, np.eye(RANK), rtol=0, atol=2e-7)
        error = np.max(np.abs(panel @ panel.T - reference @ reference.T))
        if not error <= 2e-7:
            raise ValueError(f"LSI projector differs by {error}")
        maximum_projector_error = max(maximum_projector_error, error)

    # The separate check rejects unrelated sign choices on the two exported axes.
    forward = matrix @ cells_panel - features_panel * actual_values
    adjoint = matrix.T @ features_panel - cells_panel * actual_values
    residual = np.max(np.hypot(
        np.linalg.norm(forward, axis=0),
        np.linalg.norm(adjoint, axis=0),
    ) / actual_values)
    if not residual <= 5e-8:
        raise ValueError(f"LSI two-sided relative residual is {residual}")
    relative_error = np.max(np.abs(actual_values / singular[:RANK] - 1))
    print(f"{path.name}: max singular value relative error {relative_error:.3g}, "
          f"max projector error {maximum_projector_error:.3g}, max residual {residual:.3g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("target/debug/kira-atac"))
    parser.add_argument("--matrix", type=Path, required=True, help="original peak counts, features by cells")
    parser.add_argument(
        "--signac-source",
        type=Path,
        help="trusted release's R/preprocessing.R when the Signac package is unavailable",
    )
    args = parser.parse_args()
    executable = args.binary.resolve(strict=True)
    matrix = args.matrix.resolve(strict=True)
    counts = read_counts(matrix)
    print(f"Input SHA-256 {digest(matrix)}, {counts.shape[0]} peaks, "
          f"{counts.shape[1]} barcodes, {counts.nnz} stored counts", flush=True)
    print(f"Binary SHA-256 {digest(executable)}, SciPy {scipy_version}, NumPy {np.__version__}", flush=True)

    with TemporaryDirectory(prefix="kira-atac-science-") as scratch:
        root = Path(scratch)
        mex, source, features, cells = write_mex(root, counts)
        r_arguments = []
        if args.signac_source:
            r_path = args.signac_source.resolve(strict=True)
            print(f"Signac source SHA-256 {digest(r_path)}", flush=True)
            r_arguments.append(r_path)
        subprocess.run(
            ["Rscript", "--vanilla", "-e", SIGNAC_ORACLE, source, root, str(SCALE), *r_arguments],
            check=True,
        )

        def run(*options):
            subprocess.run([executable, *options], cwd=root, check=True)

        references = {
            f"signac-{method}": mmread(root / f"signac-{method}.mtx").toarray()
            for method in range(1, 5)
        }
        references["kira"] = native_reference(counts)
        for method, expected in references.items():
            target = root / f"normalized-{method}"
            run("tfidf", "--input", mex, "--method", method, "--scale", str(SCALE), "--out", target)
            compare_normalization(target, expected, features, cells)

        for name, input_path, flags, expected in [
            ("signac-1-lsi", root / "normalized-signac-1", [], references["signac-1"]),
            ("kira-normalized-lsi", root / "normalized-kira", [], references["kira"]),
            ("kira-counts-lsi", mex, ["--counts"], references["kira"]),
        ]:
            target = root / name
            run(
                "lsi", "--input", input_path, *flags, "--components", str(RANK),
                "--oversampling", "16", "--max-iterations", "200",
                "--tolerance", "1e-9", "--out", target,
            )
            compare_lsi(target, expected, features, cells)


if __name__ == "__main__":
    main()
