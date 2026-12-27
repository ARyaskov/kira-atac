#!/usr/bin/env python3
"""Check clustered-spectrum LSI and held-out projection against NumPy."""

import argparse
import csv
import gzip
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy import sparse
from scipy.io import mmwrite


def run(binary, directory, *args):
    subprocess.run([binary, *args], cwd=directory, check=True)


def panel(path, id_column, ids, rank):
    with path.open(newline="", encoding="ascii") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader)
        rows = list(reader)
    assert header == [id_column, *(f"LSI{i+1}" for i in range(rank))]
    assert [row[0] for row in rows] == ids
    return np.asarray([[float(x) for x in row[1:]] for row in rows])


def clustered_lsi(binary, root):
    rng = np.random.default_rng(148)
    values = rng.random((160, 96))
    block = sparse.csc_matrix(values * (values > .94))
    weights = [1.0, 1.0 - 2e-10, 1.0 - 4e-10, 1.0 - 6e-10, .78, .63]
    matrix = sparse.block_diag([block * weight for weight in weights], format="csc")
    matrix.eliminate_zeros()
    n_features, n_cells = matrix.shape
    features = [f"peak-{i:04}" for i in range(n_features)]
    barcodes = [f"cell-{i:04}" for i in range(n_cells)]
    source = root / "normalized"
    source.mkdir()
    with gzip.open(source / "matrix.mtx.gz", "wb") as file:
        mmwrite(file, matrix, symmetry="general", field="real")
    with gzip.open(source / "barcodes.tsv.gz", "wt", encoding="ascii") as file:
        file.write("\n".join(barcodes) + "\n")
    with gzip.open(source / "features.tsv.gz", "wt", encoding="ascii") as file:
        file.writelines(f"{peak}\t{peak}\tPeaks\n" for peak in features)
    (source / "peaks.bed").write_text(
        "".join(f"chr1\t{2 * i}\t{2 * i + 1}\t{peak}\n" for i, peak in enumerate(features)),
        encoding="ascii",
    )
    left, reference, right_t = np.linalg.svd(matrix.toarray(), full_matrices=False)
    rank = 4
    assert reference[rank - 1] / reference[0] > 1 - 1e-8
    assert reference[rank] / reference[rank - 1] < .90
    for seed in (41, 89):
        target = root / f"lsi-{seed}"
        run(
            binary, root, "lsi", "--input", source, "--components", str(rank),
            "--max-iterations", "150", "--oversampling", "8", "--tolerance",
            "1e-9", "--seed", str(seed), "--out", target,
        )
        with (target / "singular_values.tsv").open(newline="", encoding="ascii") as file:
            result = list(csv.DictReader(file, delimiter="\t"))
        actual = np.asarray([float(row["singular_value"]) for row in result])
        np.testing.assert_allclose(actual, reference[:rank], rtol=5e-10, atol=0)
        peak_panel = panel(target / "loadings.tsv", "feature_id", features, rank)
        cell_panel = panel(target / "embeddings.tsv", "barcode", barcodes, rank) / actual
        subspace_errors = []
        for observed, expected in [(peak_panel, left[:, :rank]), (cell_panel, right_t[:rank].T)]:
            np.testing.assert_allclose(observed.T @ observed, np.eye(rank), rtol=0, atol=2e-8)
            subspace_errors.append(np.linalg.norm(observed - expected @ (expected.T @ observed), ord=2))
        forward = np.linalg.norm(matrix @ cell_panel - peak_panel * actual, axis=0)
        adjoint = np.linalg.norm(matrix.T @ peak_panel - cell_panel * actual, axis=0)
        relative_residual = np.max(np.hypot(forward, adjoint) / actual)
        assert max(subspace_errors) < 5e-8 and relative_residual < 2e-9
        print(
            f"Clustered LSI {matrix.shape}, {matrix.nnz} entries, seed {seed}, "
            f"max relative singular error {np.max(np.abs(actual/reference[:rank]-1)):.3g}, "
            f"max subspace error {max(subspace_errors):.3g}, "
            f"max two-sided residual {relative_residual:.3g}"
        )


def make_counts(binary, root, name, matrix, cells, features, reverse=False):
    with (root / f"{name}.tsv").open("w", encoding="ascii") as file:
        for peak, row in enumerate(matrix):
            for cell, count in zip(cells, row):
                for offset in range(count):
                    start = peak * 20 + offset
                    file.write(f"chr1\t{start}\t{start+1}\t{cell}\t1\n")
    intervals = [f"chr1\t{20*i}\t{20*i+20}\t{peak}\n" for i, peak in enumerate(features)]
    if reverse:
        intervals.reverse()
    (root / f"{name}.bed").write_text("".join(intervals), encoding="ascii")
    run(
        binary, root, "import-fragments", "--input", f"{name}.tsv", "--output",
        f"{name}.katac", "--sample", name, "--library", "library", "--reference", "reference",
    )
    run(
        binary, root, "matrix", "--type", "peaks", "--features", f"{name}.bed",
        "--input", f"{name}.katac", "--out", name,
    )


def signac1(counts, idf, scale):
    return np.log1p(scale * counts * idf[:, None] / counts.sum(axis=0))


def frozen_projection(binary, root):
    widths = (1, 2, 3, 4)
    features = [f"peak-{i:02}" for i in range(len(widths))]
    reference_ids = [f"reference-{i:02}" for i in range(sum(widths))]
    query_ids = ["query-A", "query-B"]
    reference_counts = np.zeros((len(widths), sum(widths)), dtype=np.int64)
    cursor = 0
    for i, width in enumerate(widths):
        reference_counts[i, cursor:cursor+width] = len(widths) - i
        cursor += width
    query_counts = np.asarray([[2, 0], [1, 6], [0, 4], [3, 1]], dtype=np.int64)
    make_counts(binary, root, "reference", reference_counts, reference_ids, features)
    make_counts(binary, root, "query", query_counts, query_ids, features, reverse=True)
    scale = 23.0
    rank = 3
    run(
        binary, root, "fit-lsi", "--input", "reference", "--method", "signac-1",
        "--scale", str(scale), "--components", str(rank), "--model", "fit.kmp",
    )
    run(binary, root, "project", "--model", "fit.kmp", "--input", "query", "--out", "projected")
    actual = panel(root / "projected" / "embeddings.tsv", "barcode", query_ids, rank)
    reference_idf = len(reference_ids) / reference_counts.sum(axis=1)
    query_idf = len(query_ids) / query_counts.sum(axis=1)
    loadings, _, _ = np.linalg.svd(signac1(reference_counts, reference_idf, scale), full_matrices=False)
    expected = signac1(query_counts, reference_idf, scale).T @ loadings[:, :rank]
    incorrect = signac1(query_counts, query_idf, scale).T @ loadings[:, :rank]

    # SVD component signs can differ. Compare the outer products of each
    # component's query scores, which retain cross-cell signs and magnitudes.
    def component_grams(scores):
        return np.einsum("ic,jc->cij", scores, scores)

    actual_grams = component_grams(actual)
    expected_grams = component_grams(expected)
    np.testing.assert_allclose(actual_grams, expected_grams, rtol=1e-10, atol=1e-10)
    assert np.max(np.abs(actual_grams - component_grams(incorrect))) > 1
    print(
        f"Held-out Signac-1 projection, max component Gram error "
        f"{np.max(np.abs(actual_grams - expected_grams)):.3g}, "
        f"error with query-refitted IDF {np.max(np.abs(actual_grams - component_grams(incorrect))):.3g}"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("target/debug/kira-atac"))
    binary = parser.parse_args().binary.resolve(strict=True)
    with TemporaryDirectory(prefix="kira-atac-lsi-cluster-") as temporary:
        root = Path(temporary)
        clustered_lsi(binary, root)
        frozen_projection(binary, root)


if __name__ == "__main__":
    main()
