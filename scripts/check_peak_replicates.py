#!/usr/bin/env python3
"""Check consensus interval support and report pairwise replicate overlap."""

import argparse
from collections import defaultdict
import gzip
from itertools import combinations
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def bed(path):
    reader = gzip.open if path.suffix == ".gz" else open
    with reader(path, "rt") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            contig, left, right, *_ = line.rstrip("\n").split("\t")
            start, end = int(left), int(right)
            if not contig or not 0 <= start < end:
                raise ValueError(f"invalid BED interval in {path}: {line.strip()}")
            yield contig, start, end


def union(segments):
    groups = defaultdict(list)
    for contig, start, end in sorted(segments):
        group = groups[contig]
        if group and start <= group[-1][1]:
            group[-1] = (group[-1][0], max(group[-1][1], end))
        else:
            group.append((start, end))
    return dict(groups)


def support(intervals):
    events = defaultdict(lambda: defaultdict(int))
    for library in intervals:
        for chrom, segments in library.items():
            for left, right in segments:
                events[chrom][left] += 1
                events[chrom][right] -= 1
    for chrom, changes in events.items():
        start, depth = None, 0
        for end, delta in sorted(changes.items()):
            if depth and end != start:
                yield chrom, start, end, depth
            start, depth = end, depth + delta
        assert depth == 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--input", action="append", required=True, help="Independent replicate as donor=BED.")
    parser.add_argument("--assembly", required=True, help="Shared assembly used to generate all BED inputs.")
    parser.add_argument("--min-samples", type=int, default=2)
    args = parser.parse_args()
    labeled = {}
    for record in args.input:
        donor, sep, filename = record.partition("=")
        if not sep or not donor or not filename or donor in labeled:
            parser.error("--input requires one unique donor label per file")
        labeled[donor] = Path(filename).resolve(strict=True)
    if len(set(labeled.values())) != len(labeled):
        parser.error("replicates must reference distinct files")
    if not 2 <= args.min_samples <= len(labeled):
        parser.error("--min-samples must be between two and the number of replicates")
    intervals = {label: union(bed(path)) for label, path in labeled.items()}
    if any(not group for group in intervals.values()):
        parser.error("every replicate needs at least one peak")
    expected = union(
        (chrom, start, end)
        for chrom, start, end, n in support(intervals.values())
        if n >= args.min_samples
    )
    with TemporaryDirectory() as tmp:
        out = Path(tmp) / "consensus.bed"
        cli = [args.binary.resolve(strict=True), "consensus-peaks", "--min-samples", str(args.min_samples)]
        for donor, path in labeled.items():
            cli.extend(["--input", f"{donor}={path}"])
        subprocess.run([*cli, "--out", out], check=True)
        actual = union(bed(out))
        assert actual == expected, "consensus spans disagree with independent support sweep"

    pairs = []
    for (left, a), (right, b) in combinations(sorted(intervals.items()), 2):
        lengths = defaultdict(int)
        for _, start, end, n in support([a, b]):
            lengths[n] += end - start
        total = lengths[1] + lengths[2]
        pairs.append({
            "left": left, "right": right, "intersecting_bases": lengths[2],
            "union_bases": total, "base_jaccard": lengths[2] / total,
        })
    print(json.dumps({
        "assembly": args.assembly,
        "min_samples": args.min_samples,
        "consensus_bases": sum(end - start for spans in actual.values() for start, end in spans),
        "pairs": pairs,
    }, indent=2))


if __name__ == "__main__":
    main()
