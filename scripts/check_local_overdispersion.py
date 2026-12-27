#!/usr/bin/env python3
"""Measure departure from a constant-rate local binomial exposure model."""

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.stats import binom

from check_atac_chemistries import labels
from check_peak_replicates import bed, union


def evaluate(fragments, peaks, producer, contigs, width, test_width):
    masks = {contig: ([lo for lo, _ in rows], [hi for _, hi in rows])
             for contig, rows in union(bed(peaks)).items()}
    depths, centers, maxima = Counter(), Counter(), defaultdict(int)
    margin = (width - test_width) // 2
    for raw in fragments:
        if raw.startswith("#"):
            continue
        chrom, start, _, barcode, *_ = raw.split("\t")
        if chrom not in contigs or barcode in producer:
            continue
        position = int(start)
        maxima[chrom] = max(maxima[chrom], position)
        block, offset = divmod(position, width)
        depths[chrom, block] += 1
        centers[chrom, block] += margin <= offset < margin + test_width

    tested = []
    for (chrom, block), n in depths.items():
        start, stop = block * width, (block + 1) * width
        if stop > maxima[chrom]:
            continue
        starts, ends = masks.get(chrom, ([], []))
        i = bisect_right(ends, start)
        if i < len(starts) and starts[i] < stop:
            continue
        tested.append((n, centers[chrom, block]))
    if not tested:
        raise ValueError("no covered non-peak blocks with usable counts")
    n, x = np.asarray(tested).T
    probability = test_width / width
    p_values = binom.sf(x - 1, n, probability)
    return {
        "blocks": int(len(n)),
        "conditional_binomial_probability": probability,
        "cuts": int(np.sum(n)),
        "central_cuts": int(np.sum(x)),
        "pearson_dispersion": float(np.mean((x - n * probability)**2
                                           / (n * probability * (1 - probability)))),
        "tails": {
            str(alpha): {
                "observed": int(np.count_nonzero(p_values <= alpha)),
                "expected_under_binomial": float(np.sum(
                    binom.sf(binom.isf(alpha, n, probability), n, probability))),
            }
            for alpha in (0.05, 0.001)
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("fragments", "peaks", "singlecell"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--contigs", nargs="+", default=["chr" + str(i) for i in range(1, 23)])
    parser.add_argument("--block-width", type=int, default=10000)
    parser.add_argument("--test-width", type=int, default=500)
    args = parser.parse_args()
    if not 0 < args.test_width < args.block_width:
        parser.error("test width must be positive and smaller than block width")
    with gzip.open(args.fragments, "rt") as fragments:
        summary = evaluate(fragments, args.peaks, labels(args.singlecell), set(args.contigs),
                           args.block_width, args.test_width)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
