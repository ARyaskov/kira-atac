#!/usr/bin/env python3
"""Check local peak inference under a specified biased null and planted effects."""

import argparse
import math
import random
import subprocess
import tempfile
from collections import Counter
from pathlib import Path


BINS = 5
BIN_SIZE = 100
NULL_REPLICATES = 80
EFFECT_REPLICATES = 20
BACKGROUND = [1, 1, 20, 1, 1]
TARGET_BIN = 2
FRAGMENTS = 100
PLANTED = 250
MAX_Q = 0.05


def exact_tail(n, k, probability):
    return math.fsum(
        math.comb(n, i) * probability**i * (1 - probability)**(n - i)
        for i in range(k, n + 1)
    )


def write_fixture(root):
    rng = random.Random(830896)
    contigs = [f"null-{i:02}" for i in range(NULL_REPLICATES)] + [
        f"signal-{i:02}" for i in range(EFFECT_REPLICATES)
    ]
    with (
        (root / "sizes").open("w") as sizes,
        (root / "weights").open("w") as weights,
        (root / "fragments").open("w") as fragments,
    ):
        counts = {}
        for contig in contigs:
            print(contig, BINS * BIN_SIZE, sep="\t", file=sizes)
            for i, weight in enumerate(BACKGROUND):
                print(contig, i * BIN_SIZE, (i + 1) * BIN_SIZE, weight, sep="\t", file=weights)
            locations = rng.choices(range(BINS), weights=BACKGROUND, k=FRAGMENTS)
            if contig.startswith("signal"):
                locations += [TARGET_BIN] * PLANTED
            for row, which in enumerate(locations):
                base = which * BIN_SIZE + rng.randrange(BIN_SIZE)
                # Single-base fragments make the two endpoint series perfectly
                # dependent. Replicate this geometry to test the conservative
                # two-endpoint correction without assuming independent ends.
                print(contig, base, base + 1, f"row-{row}", 1, sep="\t", file=fragments)
            counts[contig] = Counter(locations)
    return counts


def by_adjust(observations):
    harmonic = math.fsum(1 / rank for rank in range(1, len(observations) + 1))
    running = 1.0
    result = {}
    ascending = sorted(observations.items(), key=lambda pair: pair[1])
    for rank, (key, p) in reversed(list(enumerate(ascending, 1))):
        running = min(running, p * len(observations) * harmonic / rank)
        result[key] = running
    return result


def observe(binary, root, model, args):
    output = root / model
    subprocess.run(
        [
            binary, "call-peaks", "--input", root / "cache", "--out", output,
            "--sizes", root / "sizes", "--method", "local",
            "--background-radius", str(BINS * BIN_SIZE),
            "--bin-size", str(BIN_SIZE), "--min-insertions", "1", "--max-q", "1",
            *args,
        ],
        check=True,
    )
    result = {}
    for row in output.read_text().splitlines():
        contig, _, _, _, insertions, p, q, summit, start, end = row.split("\t")
        left, right = int(start), int(end)
        assert right - left == BIN_SIZE and left <= int(summit) < right
        key = (contig, left // BIN_SIZE)
        assert key not in result
        result[key] = (int(insertions), float(p), float(q))
    return result


def evaluate(counts, result, weights):
    probabilities = [mass / sum(weights) for mass in weights]
    all_bounds = {}
    for contig, observed in counts.items():
        total = sum(observed.values())
        for bin_id, probability in enumerate(probabilities):
            key = (contig, bin_id)
            reads = observed[bin_id]
            if reads == 0:
                assert key not in result
                all_bounds[key] = 1.0
                continue
            insertions, p, _ = result[key]
            oracle = min(1.0, 2.0 * exact_tail(total, reads, probability))
            assert insertions == 2 * reads
            assert p + 1e-14 >= oracle, (key, p, oracle)
            if reads / total <= probability:
                assert p == 1
            all_bounds[key] = p
    adjusted = by_adjust(all_bounds)
    for key, (_, _, q) in result.items():
        assert math.isclose(adjusted[key], q, rel_tol=1e-12, abs_tol=1e-13), key
    null = sum(contig.startswith("null") and q <= MAX_Q for (contig, _), q in adjusted.items())
    signal = sum(
        contig.startswith("signal") and bin_id == TARGET_BIN and q <= MAX_Q
        for (contig, bin_id), q in adjusted.items()
    )
    return null, signal


def main():
    arguments = argparse.ArgumentParser(description=__doc__)
    arguments.add_argument("binary", type=Path)
    options = arguments.parse_args()
    binary = options.binary.resolve(strict=True)
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        counts = write_fixture(root)
        subprocess.run(
            [
                binary, "import-fragments", "--input", root / "fragments",
                "--output", root / "cache", "--sample", "benchmark",
                "--library", "test", "--reference", "synthetic",
                "--coordinates", "tn5-adjusted", "--sizes", root / "sizes",
            ],
            check=True,
        )
        unweighted = evaluate(counts, observe(binary, root, "unweighted", []), [1] * BINS)
        weighted = evaluate(
            counts, observe(binary, root, "weighted", ["--background-weights", root / "weights"]),
            BACKGROUND,
        )
        print(f"Uniform null: {unweighted[0]} false calls, {unweighted[1]} planted calls.")
        print(f"Weighted null: {weighted[0]} false calls, {weighted[1]} planted calls.")
        assert weighted[0] < unweighted[0] and weighted[1] > 0


if __name__ == "__main__":
    main()
