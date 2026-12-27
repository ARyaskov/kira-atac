#!/usr/bin/env python3
"""Check depth calibration against a held-out producer barcode classification."""

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import gzip
import json
from math import fsum, isclose
from pathlib import Path
import random
import subprocess
import tarfile
from tempfile import TemporaryDirectory

from benchmark_public import truncate_bgzf


MODES = {"octave": [], "four_bins": ["--cell-call-depth-bins-per-octave", "4"],
         "exact": ["--cell-call-exact-depth"]}


def fixture(root, prefix, archive, bed):
    truncate_bgzf(prefix, root / "partial.bgz")
    lengths = Counter()
    depth = Counter()
    with gzip.open(root / "partial.bgz", "rt") as source, (root / "fragments").open("w") as dest:
        for record in source:
            if record.startswith("#"):
                continue
            contig, _, end, barcode, *_ = record.split("\t")
            lengths[contig] = max(lengths[contig], int(end))
            depth[barcode] += 1
            dest.write(record)
    with (root / "sizes").open("w") as dest:
        for contig, size in sorted(lengths.items()):
            print(contig, size, sep="\t", file=dest)
    with bed.open() as source, (root / "peaks").open("w") as dest:
        for row in source:
            if row.startswith("#"):
                continue
            contig, _, end, *_ = row.split("\t")
            if int(end.strip()) <= lengths[contig]:
                dest.write(row)
    with tarfile.open(archive, "r:gz") as source:
        barcode_file = next(member for member in source if Path(member.name).name == "barcodes.tsv")
        producer = set(source.extractfile(barcode_file).read().decode("ascii").splitlines())
    producer &= depth.keys()
    background = sorted(set(depth) - producer)
    random.Random(624789).shuffle(background)
    controls = set(background[:len(background) // 2])
    (root / "background").write_text("".join(f"{barcode}\n" for barcode in sorted(controls)))
    return depth, producer, controls


def read_tsv(path):
    with path.open() as source:
        return list(csv.DictReader(source, delimiter="\t"))


def calibrate(root, depth, producer, controls, mode):
    scores = {
        row["barcode"]: Fraction(int(row["fragments_in_peaks"]), depth[row["barcode"]])
        for row in read_tsv(root / "qc" / "cells.tsv")
    }
    bins = defaultdict(list)

    def depth_key(number):
        if mode == "exact":
            return number
        octave = number.bit_length() - 1
        width = 2**octave
        subdivisions = 4 if mode == "four_bins" else 1
        return octave, (number - width) * subdivisions // width

    for barcode in controls:
        bins[depth_key(depth[barcode])].append(scores[barcode])
    for bucket in bins.values():
        bucket.sort()
    decisions = {row["barcode"]: row for row in read_tsv(root / "qc" / "barcode_decisions.tsv")}
    p_values = {}
    floors = []
    expected = {}
    for barcode, score in scores.items():
        if barcode in controls:
            assert decisions[barcode]["called_cell"] == "false"
            continue
        bucket = bins[depth_key(depth[barcode])]
        expected[barcode] = len(bucket)
        floor = 1 / (len(bucket) + 1)
        floors.append(floor)
        p_values[barcode] = (1 + len(bucket) - bisect_left(bucket, score)) / (len(bucket) + 1)
    m = len(p_values)
    multiplier = fsum(1 / i for i in range(1, m + 1)) * m

    def adjust(values):
        best = 1.0
        for rank, (barcode, p) in reversed(list(enumerate(sorted(values.items(), key=lambda pair: pair[1]), 1))):
            best = min(best, multiplier * p / rank)
            yield barcode, best

    for barcode, q in adjust(p_values):
        row = decisions[barcode]
        assert int(row["background_barcodes_in_depth_bin"]) == expected[barcode]
        if expected[barcode]:
            assert isclose(float(row["call_p_value"]), p_values[barcode], rel_tol=3e-14)
            assert isclose(float(row["call_q_value"]), q, rel_tol=3e-14)
        else:
            assert row["call_q_value"] == "NA"
    summary = json.loads((root / "qc" / "cell_selection.json").read_text())
    if any(expected.values()):
        q_floor = min(1.0, min(multiplier * p / rank for rank, p in enumerate(sorted(floors), 1)))
        assert isclose(summary["cell_call_minimum_attainable_q"], q_floor, rel_tol=3e-14)
    return {
        name: {
            "candidates": len(group),
            "testable": sum(bool(expected[barcode]) for barcode in group),
            "called": sum(decisions[barcode]["called_cell"] == "true" for barcode in group),
        }
        for name, group in [("producer_cells", producer), ("held_out", set(p_values) - producer)]
    }, summary["cell_call_minimum_attainable_q"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ["binary", "prefix", "archive", "peaks"]:
        parser.add_argument(option, type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        depth, producer, controls = fixture(root, args.prefix, args.archive, args.peaks)
        for label, extra in MODES.items():
            output = root / label
            subprocess.run(
                [
                    args.binary.resolve(strict=True), "run", "--fragments", root / "fragments",
                    "--peaks", root / "peaks", "--sizes", root / "sizes", "--out", output,
                    "--sample", "pbmc500", "--library", "rep1", "--reference", "GRCh38-prefix",
                    "--coordinates", "tn5-adjusted", "--deduplication", "collapsed",
                    "--background-barcodes", root / "background", *extra,
                ],
                check=True,
            )
            results, floor = calibrate(output, depth, producer, controls, label)
            print(json.dumps({"mode": label, "minimum_attainable_q": floor, **results}), flush=True)


if __name__ == "__main__":
    main()
