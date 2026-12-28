#!/usr/bin/env python3
"""Measure ATAC interval recovery against independently called accessibility peaks."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re

from check_geo_donor_peaks import hit_count, territory
from check_peak_replicates import bed, support, union


AUTOSOMES = {f"chr{i}" for i in range(1, 23)}


def chromosome_lengths(path):
    lengths = {}
    for number, line in enumerate(path.read_text().splitlines(), 1):
        chrom, length = line.split()
        length = int(length)
        if chrom in lengths or length < 1:
            raise ValueError(f"invalid or repeated contig at {path}:{number}")
        lengths[chrom] = length
    if not AUTOSOMES <= lengths.keys():
        raise ValueError("expected all human autosomes in the chromosome sizes")
    return lengths


def autosomal_intervals(path, lengths):
    intervals = []
    seen = set()
    excluded = 0
    for interval in bed(path):
        chrom, _, end = interval
        if chrom not in lengths or end > lengths[chrom]:
            raise ValueError(f"BED interval disagrees with chromosome sizes in {path}: {interval}")
        if interval in seen:
            raise ValueError(f"duplicate BED interval in {path}: {interval}")
        seen.add(interval)
        if chrom in AUTOSOMES:
            intervals.append(interval)
        else:
            excluded += 1
    return intervals, excluded


def labeled_paths(values):
    paths = {}
    for value in values:
        name, sep, path = value.partition("=")
        if not sep or not path or not re.fullmatch(r"[A-Za-z0-9_.-]+", name) or name in paths:
            raise ValueError("inputs require unique labels in the form LABEL=BED")
        paths[name] = Path(path)
    return paths


def digest(path):
    checksum = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            checksum.update(block)
    return checksum.hexdigest()


def metadata(path, intervals, excluded, merged):
    return {
        "sha256": digest(path),
        "autosomal_intervals": len(intervals),
        "excluded_intervals": excluded,
        "autosomal_bases": territory(merged),
    }


def score(calls, call_union, reference, reference_union):
    midpoints = [(chrom, (start + end) // 2, (start + end) // 2 + 1)
                 for chrom, start, end in reference]
    overlap = hit_count(reference, call_union)
    midpoint_hits = hit_count(midpoints, call_union)
    shared_bases = sum(end - start for _, start, end, depth
                       in support([call_union, reference_union]) if depth == 2)
    return {
        "reference_intervals_recovered": overlap,
        "reference_interval_recall": overlap / len(reference),
        "reference_midpoints_recovered": midpoint_hits,
        "reference_midpoint_recall": midpoint_hits / len(reference),
        "reference_bases_recovered": shared_bases,
        "reference_base_recall": shared_bases / territory(reference_union),
        "called_intervals_supported": hit_count(calls, reference_union),
    }


def report(assembly, sizes, references, callsets):
    lengths = chromosome_lengths(sizes)
    result = {"assembly": assembly, "chromosome_sizes_sha256": digest(sizes),
              "references": {}, "callsets": {}}
    reference_intervals = {}
    for name, path in references.items():
        intervals, excluded = autosomal_intervals(path, lengths)
        if not intervals:
            raise ValueError(f"no autosomal positive reference intervals in {path}")
        merged = union(intervals)
        reference_intervals[name] = intervals, merged
        result["references"][name] = metadata(path, intervals, excluded, merged)
    for name, path in callsets.items():
        intervals, excluded = autosomal_intervals(path, lengths)
        merged = union(intervals)
        result["callsets"][name] = {
            **metadata(path, intervals, excluded, merged),
            "recovery": {key: score(intervals, merged, *reference)
                         for key, reference in reference_intervals.items()},
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, help="Shared BED assembly label")
    parser.add_argument("--sizes", type=Path, required=True, help="Chromosome sizes for the assembly")
    parser.add_argument("--reference", action="append", required=True, metavar="LABEL=BED")
    parser.add_argument("--calls", action="append", required=True, metavar="LABEL=BED")
    args = parser.parse_args()
    try:
        result = report(args.assembly, args.sizes, labeled_paths(args.reference),
                        labeled_paths(args.calls))
    except (ValueError, OSError, EOFError) as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
