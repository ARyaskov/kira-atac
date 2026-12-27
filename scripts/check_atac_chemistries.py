#!/usr/bin/env python3
"""Validate fragment FRiP and cell calling over whole-genome ATAC libraries."""

import argparse
from bisect import bisect_right
from collections import Counter
import csv
import gzip
from contextlib import nullcontext
import shutil
import json
from pathlib import Path
import random
import subprocess
from tempfile import TemporaryDirectory

from check_cell_calling import MODES, calibrate, read_tsv
from check_peak_replicates import bed, support, union


def labels(path):
    with path.open() as handle:
        return {row["barcode"] for row in csv.DictReader(handle) if row["is__cell_barcode"] == "1"}


def stage_fragments(path, regions, seed, every, output):
    spans = union(regions)
    lookup = {
        contig: ([left for left, _ in intervals], [right for _, right in intervals])
        for contig, intervals in spans.items()
    }
    genome = Counter()
    for contig, _, end in regions:
        genome[contig] = max(genome[contig], end)
    totals, sampled, overlaps = Counter(), Counter(), Counter()
    rng = random.Random(seed)
    sink = nullcontext(None) if output == path else gzip.open(output, "wt", compresslevel=1)
    with gzip.open(path, "rt") as source, sink as selected:
        for record in source:
            if record.startswith("#"):
                continue
            contig, start, end, barcode, *_ = record.split("\t")
            start, end = int(start), int(end)
            genome[contig] = max(genome[contig], end)
            totals[barcode] += 1
            if every != 1 and rng.randrange(every):
                continue
            sampled[barcode] += 1
            if contig in lookup:
                starts, ends = lookup[contig]
                i = bisect_right(ends, start)
                if i < len(starts) and starts[i] < end:
                    overlaps[barcode] += 1
            if selected is not None:
                selected.write(record)
    return genome, totals, sampled, overlaps


def overlap(left, right):
    lengths = Counter()
    for _, start, end, depth in support([union(left), union(right)]):
        lengths[depth] += end - start
    total = lengths[1] + lengths[2]
    return {"intersecting_bases": lengths[2], "union_bases": total,
            "jaccard": lengths[2] / total if total else None}


def verify(binary, name, fragments, producer_peaks, cell_table, every, assembly, modes, stream=False):
    producer = labels(cell_table)
    regions = list(bed(producer_peaks))
    with TemporaryDirectory(prefix="atac-chemistry-") as work:
        root = Path(work)
        fragment_file = fragments if every == 1 else root / "subsample.tsv.gz"
        sizes = root / "sizes.tsv"
        peaks = root / "peaks.bed"
        genome, full, depth, hits = stage_fragments(fragments, regions, 52188, every, fragment_file)
        if not producer <= full.keys():
            raise ValueError("producer cells are missing from the full fragment input")
        sizes.write_text("".join(f"{c}\t{n}\n" for c, n in sorted(genome.items())))
        peaks.write_text("".join(f"{c}\t{l}\t{r}\n" for c, l, r in regions))
        candidates = sorted(depth.keys() - producer)
        random.Random(83261).shuffle(candidates)
        controls = set(candidates[:len(candidates) // 2])
        background = root / "background.tsv"
        background.write_text("".join(f"{x}\n" for x in sorted(controls)))
        kept_cells = sorted(producer & depth.keys())
        if not controls or not kept_cells:
            raise ValueError("sampled library does not contain controls and producer cells")
        report = {"library": name, "assembly": assembly, "sampling_every": every, "full_rows": sum(full.values()),
                  "full_barcodes": len(full), "producer_cells": len(producer),
                  "sampled_rows": sum(depth.values()), "sampled_barcodes": len(depth),
                  "observed_producer_cells": len(kept_cells), "modes": {}}
        cache = root / "called-input.katac"
        for mode in modes:
            out = root / mode
            if stream:
                subprocess.run([binary, "call-cells", "--input", fragment_file, "--sizes", sizes,
                                "--peaks", peaks, "--background-barcodes", background,
                                "--out", out, *MODES[mode]], check=True)
            else:
                subprocess.run([binary, "run", "--fragments", fragment_file, "--sizes", sizes,
                                "--peaks", peaks, "--sample", "pbmc", "--library", name,
                                "--reference", assembly, "--coordinates", "tn5-adjusted",
                                "--deduplication", "collapsed", "--background-barcodes", background,
                                "--out", out, *MODES[mode]], check=True)
            actual = {row["barcode"]: (int(row["fragments"]), int(row["fragments_in_peaks"]))
                      for row in read_tsv(out / "qc/cells.tsv")}
            expected = {key: (count, hits[key]) for key, count in depth.items()}
            assert actual == expected, "independent fragment/peak intersection counts differ"
            result, floor = calibrate(out, depth, set(kept_cells), controls, mode)
            report["modes"][mode] = {"minimum_attainable_q": floor, **result}

            if not stream and mode == modes[-1]:
                (out / "fragments.katac").rename(cache)
            shutil.rmtree(out)
        if stream:
            return report
        barcodes = root / "cells.tsv"
        barcodes.write_text("".join(f"{x}\n" for x in kept_cells))
        output = root / "called.bed"
        subprocess.run([binary, "call-peaks", "--input", cache, "--sizes", sizes, "--out", output,
                        "--method", "local", "--peak-boundaries", "tested", "--barcodes", barcodes],
                       check=True)
        observed = list(bed(output))
        report["local_peaks"] = {"called": len(observed), "producer": len(regions),
                                 **overlap(observed, regions)}
        return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("name")
    for option in ("fragments", "peaks", "singlecell"):
        parser.add_argument(option, type=Path)
    parser.add_argument("--every", type=int, default=1)
    parser.add_argument("--stream", action="store_true", help="Validate calls only, without a KATAC or peak calling")
    parser.add_argument("--assembly", required=True)
    parser.add_argument("--mode", choices=MODES, action="append")
    args = parser.parse_args()
    if args.every < 1:
        parser.error("--every must be positive")
    report = verify(args.binary.resolve(), args.name, args.fragments, args.peaks, args.singlecell,
                    args.every, args.assembly, args.mode or list(MODES), args.stream)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
