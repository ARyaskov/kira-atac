#!/usr/bin/env python3
"""Extract nonoverlapping null windows from held-out background barcode fragments."""

import argparse
from bisect import bisect_right
from collections import Counter
import gzip
from pathlib import Path
import sys

from calibrate_peak_background import HEADER
from check_atac_chemistries import labels
from check_geo_donor_peaks import SAMPLES, cells
from check_peak_replicates import bed, union


def collect(args):
    contigs = {f"chr{i}" for i in range(1, 23)}
    sizes = {c: int(n) for c, n in map(str.split, args.sizes.read_text().splitlines())
             if c in contigs}
    if sizes.keys() != contigs:
        raise ValueError("expected sizes for all 22 autosomes")
    producer = (cells(args.singlecell, args.geo_donor) if args.geo_donor
                else labels(args.singlecell))
    if not producer:
        raise ValueError("empty producer callset")
    mask = {c: ([l for l, _ in intervals], [r for _, r in intervals])
            for c, intervals in union(bed(args.peaks)).items()}
    endpoint_names = ("left", "right") if args.endpoint == "both" else (args.endpoint,)
    strata = {(radius, endpoint): (Counter(), Counter())
              for radius in args.radius for endpoint in endpoint_names}
    path = sys.stdin.buffer if args.fragments == Path("-") else args.fragments
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, start, end, barcode, *_ = line.rstrip("\r\n").split("\t")
            if chrom not in contigs or barcode in producer:
                continue
            positions = {"left": int(start), "right": int(end) - 1}
            if not 0 <= positions["left"] <= positions["right"] < sizes[chrom]:
                raise ValueError(f"invalid fragment on {chrom}")
            for (radius, endpoint), (total, central) in strata.items():
                width = args.bin_size + 2 * radius
                block, offset = divmod(positions[endpoint], width)
                key = chrom, block
                total[key] += 1
                if radius <= offset < radius + args.bin_size:
                    central[key] += 1
    return {key: stratify(args.bin_size, key[0], counts, sizes, mask)
            for key, counts in strata.items()}


def stratify(bin_size, radius, counts, sizes, mask):
    total, central = counts
    width = bin_size + 2 * radius
    probability = bin_size / width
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
    parser.add_argument("--radius", type=int, action="append")
    parser.add_argument("--endpoint", choices=["left", "right", "both"], default="left")
    parser.add_argument("--geo-donor", choices=SAMPLES,
                        help="Interpret the label file as GSE178428 study metadata")
    args = parser.parse_args()
    args.radius = args.radius or [5000]
    if args.bin_size < 1 or len(set(args.radius)) != len(args.radius) or any(
        radius < 1 or radius % args.bin_size for radius in args.radius
    ):
        parser.error("radii must be distinct positive multiples of bin size")
    if args.training.resolve() == args.holdout.resolve() or any(
        p.exists() for p in [args.training, args.holdout]
    ):
        parser.error("training and holdout must name distinct new paths")
    strata = collect(args)
    if any(not values for rows in strata.values() for values in rows.values()):
        raise ValueError("every stratum needs windows on odd and even autosomes")
    multiple = len(strata) != 1
    if multiple:
        args.training.mkdir()
        args.holdout.mkdir()
    for (radius, endpoint), rows in strata.items():
        for location, partition in ((args.training, "odd"), (args.holdout, "even")):
            path = location / f"{radius}-{endpoint}.tsv" if multiple else location
            with path.open("x") as handle:
                print(*HEADER, sep="\t", file=handle)
                for row in rows[partition]:
                    print(*row, sep="\t", file=handle)


if __name__ == "__main__":
    main()
