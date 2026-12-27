#!/usr/bin/env python3
"""Extract nonoverlapping null windows from held-out background barcode fragments."""

import argparse
from bisect import bisect_right
from collections import Counter
import gzip
from pathlib import Path

from calibrate_peak_background import HEADER
from check_atac_chemistries import labels
from check_peak_replicates import bed, union


def collect(args):
    contigs = {f"chr{i}" for i in range(1, 23)}
    sizes = {c: int(n) for c, n in map(str.split, args.sizes.read_text().splitlines())
             if c in contigs}
    if sizes.keys() != contigs:
        raise ValueError("expected sizes for all 22 autosomes")
    producer = labels(args.singlecell)
    if not producer:
        raise ValueError("empty producer callset")
    mask = {c: ([l for l, _ in intervals], [r for _, r in intervals])
            for c, intervals in union(bed(args.peaks)).items()}
    total, central = Counter(), Counter()
    width = args.bin_size + 2 * args.radius
    with gzip.open(args.fragments, "rt") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, start, end, barcode, *_ = line.split("\t")
            if chrom not in contigs or barcode in producer:
                continue
            position = int(start) if args.endpoint == "left" else int(end) - 1
            if not 0 <= position < sizes[chrom]:
                raise ValueError(f"endpoint outside {chrom}")
            block, offset = divmod(position, width)
            total[chrom, block] += 1
            central[chrom, block] += args.radius <= offset < args.radius + args.bin_size

    probability = args.bin_size / width
    rows = {"odd": [], "even": []}
    for (chrom, block), n in sorted(total.items()):
        start, end = block * width, (block + 1) * width
        if end > sizes[chrom]:
            continue
        starts, ends = mask.get(chrom, ([], []))
        i = bisect_right(ends, start)
        if i < len(starts) and starts[i] < end:
            continue
        partition = "odd" if int(chrom[3:]) % 2 else "even"
        rows[partition].append((chrom, start, end, n, central[chrom, block], probability))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("fragments", "peaks", "singlecell", "sizes", "training", "holdout"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--bin-size", type=int, default=500)
    parser.add_argument("--radius", type=int, default=5000)
    parser.add_argument("--endpoint", choices=["left", "right"], default="left")
    args = parser.parse_args()
    if args.bin_size < 1 or args.radius < 1 or args.radius % args.bin_size:
        parser.error("radius must be a positive multiple of bin size")
    if args.training.resolve() == args.holdout.resolve() or any(
        p.exists() for p in [args.training, args.holdout]
    ):
        parser.error("training and holdout must name distinct new files")
    rows = collect(args)
    if any(not partition for partition in rows.values()):
        raise ValueError("null panels require windows on odd and even autosomes")
    for name, data in ((args.training, rows["odd"]), (args.holdout, rows["even"])):
        with name.open("x") as handle:
            print(*HEADER, sep="\t", file=handle)
            for row in data:
                print(*row, sep="\t", file=handle)


if __name__ == "__main__":
    main()
