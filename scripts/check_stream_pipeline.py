"""Stream an exact synthetic library through counts, lazy LSI and AnnData."""
import argparse
import json
from pathlib import Path
import random
import resource
import subprocess
import sys
from tempfile import TemporaryDirectory
import time

import numpy as np


def check(binary, rows, root):
    rng = random.Random(178)
    expected = np.zeros((128, 96), dtype=np.uint64)
    copies, tail = divmod(rows, 32768)
    chunks = []
    for i in range(32768):
        c = i % 96
        r = (c % 4) * 32 + rng.randrange(32) if rng.random() < 0.9 else rng.randrange(128)
        start = r * 100
        chunks.append(f"chr1\t{start}\t{start+80}\tb{c:03}\t2\n".encode())
        expected[r, c] += copies + (i < tail)
    (root / "sizes").write_text("chr1\t12800\n")
    (root / "peaks").write_text("".join(f"chr1\t{100*i}\t{100*i+100}\n" for i in range(128)))
    before = time.monotonic()
    block = b"".join(chunks)
    with subprocess.Popen([binary, "matrix", "--type", "peaks", "--input", "-",
                           "--fragment-coordinates", "tn5-adjusted", "--sizes", "sizes",
                           "--features", "peaks", "--out", "counts"], cwd=root, stdin=subprocess.PIPE) as p:
        for _ in range(copies):
            p.stdin.write(block)
        p.communicate(b"".join(chunks[:tail]))
        if p.returncode:
            raise RuntimeError("streaming counts failed")
    counted = time.monotonic()
    subprocess.run([binary, "lsi", "--input", "counts", "--counts", "--method", "signac-1", "--components", "4",
                    "--out", "lsi", "--oversampling", "24"], cwd=root, check=True)
    for fmt in ("h5ad", "zarr"):
        subprocess.run([binary, "interchange", "--native", "--from", "kira-mex", "--input",
                        "counts", "--lsi", "lsi", "--to", fmt, "--out", fmt], cwd=root, check=True)
    elapsed = time.monotonic() - before
    rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    import anndata as ad

    tf = expected / expected.sum(axis=0)
    idf = expected.shape[1] / expected.sum(axis=1)
    _, singular, vectors = np.linalg.svd(np.log1p(10000.0 * tf * idf[:, None]), full_matrices=False)
    embedding = vectors[:4].T * singular[:4]
    for kind, reader in (("h5ad", ad.read_h5ad), ("zarr", ad.read_zarr)):
        data = reader(root / kind)
        assert list(data.obs_names) == [f"b{i:03}" for i in range(96)]
        assert list(data.var_names) == [f"chr1:{100*i}-{100*i+100}" for i in range(128)]
        np.testing.assert_array_equal(data.layers["counts"].toarray(), expected.T)
        actual = data.obsm["X_lsi"]
        np.testing.assert_allclose(actual @ actual.T, embedding @ embedding.T, rtol=1e-6, atol=1e-8)
    print(json.dumps(dict(rows=rows, nonzero=int(np.count_nonzero(expected)), count_seconds=counted-before,
                          pipeline_seconds=elapsed, peak_child_rss_bytes=rss if sys.platform=="darwin" else rss*1024)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--rows", type=int, default=100_000_000)
    args = parser.parse_args()
    if args.rows < 32768:
        parser.error("at least one complete block is required")
    with TemporaryDirectory() as directory:
        check(args.binary.resolve(), args.rows, Path(directory))
