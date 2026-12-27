#!/usr/bin/env python3
"""Estimate oriented insertion propensities from independent control cuts."""

import argparse
from collections import Counter
import gzip
from itertools import product
from pathlib import Path
import sys

from check_peak_replicates import bed, union
from make_sequence_exposure import COMPLEMENT, fasta


def read_cuts(path, selected):
    cuts = {chrom: Counter() for chrom in selected}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            chrom, start, end, _, _, strand = line.rstrip("\r\n").split("\t")
            begin, stop = int(start), int(end)
            if begin < 0 or stop != begin + 1 or strand not in {"+", "-"}:
                raise ValueError("control cuts must be stranded one-base BED6 intervals")
            if chrom in selected:
                cuts[chrom][begin, strand] += 1
    return cuts


def fit(reference, control_cuts, callable_bed, k):
    callable_ranges = union(bed(callable_bed))
    if not callable_ranges:
        raise ValueError("empty callable genome")
    per_contig = read_cuts(control_cuts, callable_ranges)
    genomic, inserted = Counter(), Counter()
    half = k // 2
    contexts = {"".join(x) for x in product("ACGT", repeat=k)}
    for chrom, dna in fasta(reference):
        if chrom not in callable_ranges:
            continue
        cuts = per_contig.pop(chrom)
        for start, end in callable_ranges[chrom]:
            if end > len(dna):
                raise ValueError(f"callable interval exceeds {chrom}")
            for pos in range(max(start, half), min(end, len(dna) - half)):
                context = dna[pos - half:pos + half + 1]
                if context not in contexts:
                    continue
                reverse = context.translate(COMPLEMENT)[::-1]
                genomic.update((context, reverse))
                inserted[context] += cuts.get((pos, "+"), 0)
                inserted[reverse] += cuts.get((pos, "-"), 0)
    if per_contig:
        raise ValueError(f"missing callable reference contigs {sorted(per_contig)}")
    observations, opportunities = sum(inserted.values()), sum(genomic.values())
    if not observations or not opportunities:
        raise ValueError("no independent control cuts with canonical context in callable intervals")
    mean_rate = observations / opportunities
    # One prior cut at the global background rate. Unsampled contexts remain neutral.
    return [(ctx, (inserted[ctx] + 1) / (genomic[ctx] * mean_rate + 1))
            for ctx in sorted(contexts)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("control_cuts", type=Path)
    parser.add_argument("callable_bed", type=Path)
    parser.add_argument("--k", type=int, choices=(1, 3, 5, 7, 9), default=5)
    args = parser.parse_args()
    rates = fit(args.reference, args.control_cuts, args.callable_bed, args.k)
    print("kmer\trelative_rate")
    for context, rate in rates:
        print(f"{context}\t{rate:.17g}", file=sys.stdout)


if __name__ == "__main__":
    main()
