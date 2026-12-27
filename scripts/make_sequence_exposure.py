#!/usr/bin/env python3
"""Convert independently calibrated sequence rates into local peak exposure."""

import argparse
import csv
import gzip
from itertools import groupby
from math import isfinite
from pathlib import Path
import sys


COMPLEMENT = str.maketrans("ACGT", "TGCA")


def fasta(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        name, pieces, seen = None, [], set()
        for raw in stream:
            line = raw.strip()
            if line.startswith(">"):
                if name is not None:
                    if not pieces:
                        raise ValueError(f"empty FASTA contig {name}")
                    yield name, "".join(pieces).upper()
                fields = line[1:].split()
                if not fields or fields[0] in seen:
                    raise ValueError("FASTA contig IDs must be nonempty and unique")
                name, pieces = fields[0], []
                seen.add(name)
            elif line:
                if name is None:
                    raise ValueError("FASTA sequence precedes the first contig ID")
                pieces.append(line)
        if name is None or not pieces:
            raise ValueError("missing final FASTA contig sequence")
        yield name, "".join(pieces).upper()


def weights(path, scale):
    with path.open() as stream:
        reader = csv.reader(stream, delimiter="\t")
        if next(reader, None) != ["kmer", "relative_rate"]:
            raise ValueError("expected kmer and relative_rate header")
        result = {}
        for bases, raw in reader:
            rate = float(raw)
            if not isfinite(rate) or rate <= 0 or not 0 < rate * scale < 2**63:
                raise ValueError("rates must be positive and scale to finite integer exposure")
            if bases in result or not bases or set(bases) - set("ACGT"):
                raise ValueError("invalid or repeated sequence context")
            result[bases] = max(1, round(rate * scale))
    lengths = {len(bases) for bases in result}
    if len(lengths) != 1:
        raise ValueError("context rates need one common nonempty context length")
    k = lengths.pop()
    if not k % 2 or k > 9 or len(result) != 4**k:
        raise ValueError("provide every canonical context for an odd length from one to nine")
    return result, k // 2


def write_track(reference, rates, flank, scale, output):
    """Write a complete track with independent orientations for cut classes."""
    right_rates = {k: rates[k.translate(COMPLEMENT)[::-1]] for k in rates}
    for contig, dna in fasta(reference):
        def pair(position):
            if position < flank or position + flank >= len(dna):
                return scale, scale
            context = dna[position - flank:position + flank + 1]
            if context not in rates:
                return scale, scale
            return rates[context], right_rates[context]

        start = 0
        for (left, right), run in groupby(map(pair, range(len(dna)))):
            end = start + sum(1 for _ in run)
            print(contig, start, end, left, right, sep="\t", file=output)
            start = end


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("independent_rates", type=Path)
    parser.add_argument("--scale", type=int, default=1000)
    args = parser.parse_args()
    if not 1 <= args.scale <= 1_000_000:
        parser.error("scale must be between 1 and 1000000")
    rates, flank = weights(args.independent_rates, args.scale)
    write_track(args.reference, rates, flank, args.scale, sys.stdout)


if __name__ == "__main__":
    main()
