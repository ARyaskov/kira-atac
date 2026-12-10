"""Run the two persisted fragment-to-MEX stages using SnapATAC2 2.10.0."""

import argparse
import gzip
from importlib.metadata import version
import os
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["import", "matrix"])
    parser.add_argument("cache", type=Path)
    parser.add_argument("input", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()

    if version("snapatac2") != "2.10.0":
        parser.error("the reference tool must be SnapATAC2 2.10.0")
    for name in ("RAYON_NUM_THREADS", "POLARS_MAX_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[name] = "1"
    import snapatac2 as snap

    if args.stage == "import":
        adata = snap.pp.import_fragments(
            args.input, chrom_sizes={"chr1": 248956422}, is_paired=True, file=args.cache,
            min_num_fragments=1, sorted_by_barcode=False, n_jobs=1, tempdir=args.out,
        )
        adata.close()
        return

    peaks = [line.split("\t")[-1] for line in args.input.read_text().splitlines()]
    adata = snap.read(args.cache, backed="r")
    try:
        matrix = snap.pp.make_peak_matrix(
            adata, peak_file=args.input, inplace=False, min_frag_size=None, max_frag_size=None,
            counting_strategy="insertion",
        )
    finally:
        adata.close()

    cells = sorted(matrix.obs_names)
    row_ids = {name: index for index, name in enumerate(peaks, 1)}
    cell_ids = {name: index for index, name in enumerate(cells, 1)}
    feature_axis = list(matrix.var_names)
    cell_axis = list(matrix.obs_names)
    if set(feature_axis) != set(peaks):
        raise RuntimeError("SnapATAC2 peak identities differ")
    coo = matrix.X.tocoo()
    if coo.dtype.kind not in "iu":
        raise RuntimeError("SnapATAC2 produced a noninteger count matrix")
    entries = sorted(
        (cell_ids[cell_axis[cell]], row_ids[feature_axis[feature]], int(count))
        for cell, feature, count in zip(coo.row, coo.col, coo.data)
        if count
    )
    args.out.mkdir()
    with gzip.open(args.out / "matrix.mtx.gz", "wt", encoding="ascii", compresslevel=6) as stream:
        stream.write("%%MatrixMarket matrix coordinate integer general\n")
        stream.write(f"{len(peaks)} {len(cells)} {len(entries)}\n")
        for cell, feature, count in entries:
            stream.write(f"{feature} {cell} {count}\n")
    with gzip.open(args.out / "barcodes.tsv.gz", "wt", encoding="ascii", compresslevel=6) as stream:
        stream.write("".join(f"{cell}\n" for cell in cells))
    with gzip.open(args.out / "features.tsv.gz", "wt", encoding="ascii", compresslevel=6) as stream:
        stream.write("".join(f"{peak}\t{peak}\tPeaks\n" for peak in peaks))
    with (args.out / "peaks.bed").open("w", encoding="ascii") as stream:
        for line in args.input.read_text().splitlines():
            stream.write("\t".join(line.split("\t")[:3]) + "\n")


if __name__ == "__main__":
    main()
