#!/usr/bin/env python3
"""Evaluate local peaks from full-depth GSE178428 control libraries."""

import argparse
from bisect import bisect_left
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile

from check_peak_replicates import bed, support, union


PRIMARY = {"chr" + str(i) for i in [*range(1, 23), "X", "Y"]}
SAMPLES = {"Donor1": "GSM5390933", "Donor2": "GSM5390934"}


def cells(path, donor):
    experiment = f"Control_1hr_{donor}_S1"
    published_prefix = f"Control_1h_{donor}_S1_"
    fragment_prefix = f"{experiment}_"
    result = set()
    with gzip.open(path, "rt") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["Experiment"] != experiment:
                continue
            prefix = row["cellBarcode"]
            suffix = prefix.removeprefix(published_prefix)
            if (row["Donor"] != donor or row["Condition"] != "Control_1h"
                    or prefix == suffix or not re.fullmatch(r"BC[0-9]+_N[0-9]+", suffix)):
                raise ValueError(f"unexpected cell metadata for {donor}")
            barcode = fragment_prefix + suffix
            if barcode in result:
                raise ValueError(f"duplicate cell metadata for {barcode}")
            result.add(barcode)
    if not result:
        raise ValueError(f"no selected cells for {donor}")
    return result


class Subsample:
    """Draw a uniform subset without replacement, preserving input order."""

    def __init__(self, total, target, seed):
        if not 0 < target <= total:
            raise ValueError("require 0 < target <= eligible rows")
        self.total = total
        self.target = target
        self.rng = random.Random(seed)

    def take(self):
        if not self.total:
            raise ValueError("more eligible fragments than declared")
        retain = self.rng.randrange(self.total) < self.target
        self.total -= 1
        self.target -= int(retain)
        return retain


def stage_cuts(stream, target, selected, lengths, sample=None):
    seen = set()
    counts = Counter()
    observed = set()
    current = None
    last_start = -1
    unique = set()
    rows = 0
    for line in stream:
        cols = line.rstrip("\r\n").split("\t")
        if len(cols) != 4:
            raise ValueError("expected four-column GSE178428 fragment table")
        chrom, start, end, barcode = cols
        rows += 1
        if chrom not in lengths or barcode not in selected:
            continue
        start, end = int(start), int(end)
        if not 0 <= start < end <= lengths[chrom]:
            raise ValueError("fragment disagrees with the hg19 dictionary")
        if chrom != current:
            if chrom in observed:
                raise ValueError("input repeats a primary contig group")
            observed.add(chrom)
            current, last_start = chrom, -1
        if start < last_start:
            raise ValueError("input is not position-sorted")
        if start != last_start:
            unique.clear()
            last_start = start
        pair = (end, barcode)
        # BAP resolves duplicates on the original coordinates and bead IDs.
        # A post-merge collision in the published cell axis is one molecule here.
        if pair in unique:
            continue
        unique.add(pair)
        seen.add(barcode)
        if sample is not None and not sample.take():
            continue
        target.write(f"{chrom}\t{start}\t{end}\t{barcode}\t1\n")
        counts[chrom] += 1
    if sample is not None and (sample.total or sample.target):
        raise ValueError("fewer eligible fragments than declared")
    if seen != selected:
        raise ValueError(f"missing {len(selected - seen)} annotated cells")
    return rows, counts


def call(args):
    sample = Subsample(*args.subsample) if args.subsample else None
    selected = cells(args.cells, args.donor)
    lengths = {c: int(n) for c, n in map(str.split, args.sizes.read_text().splitlines())
               if c in PRIMARY}
    if lengths.keys() != PRIMARY:
        raise ValueError("expected all primary nuclear chromosomes in genome sizes")
    args.output = args.output.resolve()
    if args.output.exists():
        raise FileExistsError(args.output)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as work:
        root = Path(work)
        sizes = root / "hg19.primary.sizes"
        sizes.write_text("".join(f"{c}\t{n}\n" for c, n in sorted(lengths.items())))
        out = root / "called.bed"
        command = [args.binary.resolve(), "call-peaks", "--method", "local",
                   "--adjusted-fragments", "--input", "-", "--sizes", sizes, "--out", out,
                   "--peak-boundaries", "tested"]
        if args.rho is not None:
            command.extend(["--background-rho", str(args.rho)])
        if args.bounds is not None:
            command.extend(["--background-rho-bounds", args.bounds])
        with subprocess.Popen(command, stdin=subprocess.PIPE, text=True) as process:
            with gzip.open(fileobj_for(args.fragments), mode="rt") as stream:
                rows, counts = stage_cuts(stream, process.stdin, selected, lengths, sample)
            process.stdin.close()
            if process.wait():
                raise RuntimeError(f"peak caller failed with exit {process.returncode}")
        if not {f"chr{i}" for i in range(1, 23)} <= counts.keys():
            raise ValueError("at least one autosome has no selected fragments")
        out.rename(args.output)
    print(json.dumps({"sample": SAMPLES[args.donor], "source_rows": rows,
                      "selected_cells": len(selected), "selected_rows": sum(counts.values()),
                      "subsample": args.subsample,
                      "contigs": sorted(counts), "peaks": sum(1 for _ in bed(args.output))}))


def fileobj_for(path):
    return sys.stdin.buffer if path == Path("-") else path


def territory(data):
    return sum(stop - start for regions in data.values() for start, stop in regions)


def hit_count(bins, territory_by_chrom):
    """Count original intervals overlapping any disjoint reference segment."""
    hits = 0
    for chrom, start, end in bins:
        segments = territory_by_chrom.get(chrom, [])
        index = bisect_left(segments, (end,))
        hits += index > 0 and segments[index - 1][1] > start
    return hits


def compare(args):
    a, b = (union(bed(path)) for path in args.called)
    study = [(c, l, r) for c, l, r in bed(args.study_peaks) if c in PRIMARY]
    reference = union(study)
    if not reference:
        raise ValueError("study peak set is empty")
    overlap = [(c, l, r) for c, l, r, n in support([a, b]) if n == 2]
    with tempfile.TemporaryDirectory() as work:
        out = Path(work) / "consensus.bed"
        subprocess.run([args.binary.resolve(), "consensus-peaks", "--min-samples", "2",
                        "--input", f"Donor1={args.called[0].resolve()}",
                        "--input", f"Donor2={args.called[1].resolve()}", "--out", out], check=True)
        if union(bed(out)) != union(overlap):
            raise ValueError("consensus differs from independent interval sweep")
    common = sum(r - l for _, l, r in overlap)
    combined = territory(a) + territory(b) - common
    result = {"shared_bases": common,
              "between_donor_jaccard": common / combined if combined else None}
    result["study_intervals"] = len(study)
    result["study_bases"] = territory(reference)
    for donor, called, path in zip(SAMPLES, [a, b], args.called, strict=True):
        bases = sum(r - l for _, l, r, n in support([called, reference]) if n == 2)
        bins = list(bed(path))
        result[donor] = {"called_bins": len(bins), "bins_overlapping_study": hit_count(bins, reference),
                         "study_intervals_overlapping_calls": hit_count(study, called),
                         "called_bases": territory(called), "study_overlap_bases": bases,
                         "study_jaccard": bases / (territory(called) + territory(reference) - bases)}
    print(json.dumps(result, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    caller = sub.add_parser("call")
    for name in ["binary", "fragments", "sizes", "cells", "output"]:
        caller.add_argument(name, type=Path)
    caller.add_argument("--donor", required=True, choices=SAMPLES)
    background = caller.add_mutually_exclusive_group()
    background.add_argument("--rho", type=float)
    background.add_argument("--bounds", type=Path)
    caller.add_argument("--subsample", type=int, nargs=3, metavar=("ELIGIBLE", "TARGET", "SEED"),
                        help="Uniformly thin the deduplicated selected fragments")
    comparator = sub.add_parser("compare")
    comparator.add_argument("binary", type=Path)
    comparator.add_argument("study_peaks", type=Path)
    comparator.add_argument("called", nargs=2, type=Path)
    args = parser.parse_args()
    {"call": call, "compare": compare}[args.command](args)


if __name__ == "__main__":
    main()
