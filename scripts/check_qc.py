#!/usr/bin/env python3
"""Validate ATAC QC by streaming a fragment-table oracle and optional Signac code."""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import csv
import gzip
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


WINDOWS = {"signac_fast": (500, 901, 1000), "archr_default": (50, 1901, 2000)}
METRICS = (
    "fragments", "supporting_pairs", "fragments_in_peaks",
    "supporting_pairs_in_peaks", "insertions_in_peaks",
    "nucleosome_free_fragments", "mononucleosome_fragments",
    "dinucleosome_fragments", "trinucleosome_fragments",
)


def lines(path):
    open_text = gzip.open if path.suffix in (".gz", ".bgz", ".bgzf") else open
    with open_text(path, "rt") as stream:
        for line in stream:
            if line.strip() and not line.startswith("#"):
                yield line.rstrip("\n").split("\t")


def peak_union(path):
    contigs = defaultdict(list)
    for contig, left, right, *_ in lines(path):
        contigs[contig].append((int(left), int(right)))
    result = {}
    for contig, intervals in contigs.items():
        merged = []
        for left, right in sorted(intervals):
            if merged and merged[-1][1] >= left:
                merged[-1] = (merged[-1][0], max(merged[-1][1], right))
            else:
                merged.append((left, right))
        result[contig] = list(zip(*merged))
    return result


def overlaps(union, left, right):
    starts, ends = union
    i = bisect_left(starts, right) - 1
    return i >= 0 and ends[i] > left


def tss_windows(path, sizes):
    sites = defaultdict(set)
    for contig, start, end, _, _, strand, *_ in lines(path):
        assert strand in ("+", "-")
        sites[contig].add((int(start) if strand == "+" else int(end) - 1, strand))
    result = {}
    exposure = defaultdict(Counter)
    for contig, positions in sites.items():
        result[contig] = list(zip(*sorted(positions)))
        for position, _ in positions:
            for label, (radius, flank_start, flank_end) in WINDOWS.items():
                for offset in range(-flank_end, flank_end + 1):
                    if 0 <= position + offset < sizes[contig]:
                        exposure[label]["center"] += abs(offset) <= radius
                        exposure[label]["flank"] += abs(offset) >= flank_start
    return result, exposure


def compute(fragments, peaks, sites):
    stats = defaultdict(Counter)
    profiles = defaultdict(Counter)
    lengths = Counter()
    for contig, start, end, barcode, support, *_ in lines(fragments):
        left, right, pairs = int(start), int(end), int(support)
        length = right - left
        row = stats[barcode]
        lengths[length] += 1
        row["fragments"] += 1
        row["supporting_pairs"] += pairs
        union = peaks.get(contig, ((), ()))
        if overlaps(union, left, right):
            row["fragments_in_peaks"] += 1
            row["supporting_pairs_in_peaks"] += pairs
        for metric, (minimum, maximum) in zip(
            METRICS[5:], [(0, 147), (147, 294), (294, 441), (441, 588)]
        ):
            row[metric] += minimum <= length < maximum
        row["length_147"] += length == 147
        positions, strands = sites.get(contig, ((), ()))
        for cut in (left, right - 1):
            row["insertions_in_peaks"] += overlaps(union, cut, cut + 1)
            start = bisect_left(positions, cut - 2000)
            end = bisect_right(positions, cut + 2000)
            for pos, strand in zip(positions[start:end], strands[start:end]):
                signed = cut - pos if strand == "+" else pos - cut
                distance = abs(signed)
                for label, (radius, flank_start, flank_end) in WINDOWS.items():
                    if distance <= flank_end:
                        profiles[label][signed] += 1
                        row[(label, "center")] += distance <= radius
                        row[(label, "flank")] += distance >= flank_start
    return stats, profiles, lengths


def read_tsv(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def equal(actual, expected, field, barcode=None):
    if actual != expected:
        raise ValueError(f"{field} for {barcode}: observed {actual!r}, expected {expected!r}")


def ratio_is(actual, top, bottom, field, barcode):
    if bottom == 0:
        equal(actual, "NA", field, barcode)
    elif not math.isclose(float(actual), top / bottom, rel_tol=2e-14, abs_tol=2e-14):
        equal(actual, top / bottom, field, barcode)


def compare(output, stats, profile, lengths, exposure, label, signac=False):
    observed = {row["barcode"]: row for row in read_tsv(output / "cells.tsv")}
    equal(set(observed), set(stats), "barcode identity")
    mean_flank = sum(v[label, "flank"] for v in stats.values()) / len(stats)
    for barcode, counts in stats.items():
        if signac:
            counts = counts.copy()
            counts["mononucleosome_fragments"] -= counts["length_147"]
        row = observed[barcode]
        for metric in METRICS:
            equal(int(row[metric]), counts[metric], metric, barcode)
        for col, num, den in [
            ("fragment_frip", "fragments_in_peaks", "fragments"),
            ("read_support_frip", "supporting_pairs_in_peaks", "supporting_pairs"),
            ("insertion_frip", "insertions_in_peaks", "fragments"),
            ("nucleosome_signal", "mononucleosome_fragments", "nucleosome_free_fragments"),
        ]:
            ratio_is(row[col], counts[num], counts[den] * (2 if col == "insertion_frip" else 1), col, barcode)
        center = counts[label, "center"]
        flank = counts[label, "flank"]
        equal(int(row["tss_center_insertions"]), center, "center TSS insertions", barcode)
        equal(int(row["tss_flank_insertions"]), flank, "flank TSS insertions", barcode)
        if signac and not flank:
            flank = mean_flank
        ratio_is(row["tss_enrichment"], center * exposure["flank"], flank * exposure["center"],
                 "TSS enrichment", barcode)
    aggregate = {int(r["offset"]): int(r["insertions"]) for r in read_tsv(output / "tss_profile.tsv")}
    equal(aggregate, profile, "strand-oriented aggregate profile")
    histogram = {int(r["length"]): int(r["fragments"]) for r in read_tsv(output / "fragment_lengths.tsv")}
    equal(histogram, lengths, "fragment length histogram")
    defined = sum(row["tss_enrichment"] != "NA" for row in observed.values())
    print(f"{label}: {len(stats):,} barcodes, {defined:,} with a defined TSS score, "
          f"{sum(profile.values()):,} signed insertion events.", flush=True)


SIGNAC = """
args <- commandArgs(trailingOnly = TRUE)
Sys.setenv(PKG_LIBS="-lz")
Rcpp::sourceCpp(args[[1]], cacheDir=args[[2]])
tab <- groupCommand(args[[3]], verbose=FALSE)
write.table(tab, args[[4]], sep="\\t", row.names=FALSE, quote=FALSE)
"""


def compare_signac(source, fragments, stats, scratch):
    script = scratch / "signac_oracle.R"
    script.write_text(SIGNAC)
    path = scratch / "signac.tsv"
    subprocess.run(
        ["Rscript", script, source, scratch / "rcpp", fragments, path], check=True
    )
    actual = {row["CB"]: row for row in read_tsv(path)}
    equal(set(actual), set(stats), "Signac barcode identity")
    for barcode, counts in stats.items():
        signac = actual[barcode]
        for metric, reference in [
            ("fragments", "frequency_count"),
            ("supporting_pairs", "reads_count"),
            ("nucleosome_free_fragments", "nucleosome_free"),
        ]:
            equal(counts[metric], int(signac[reference]), f"Signac {reference}", barcode)
        # Signac 1.17.1 uses length > 147. KIRA includes length == 147.
        equal(counts["mononucleosome_fragments"] - counts["length_147"],
              int(signac["mononucleosomal"]), "Signac mononucleosomal", barcode)
    boundary = sum(c["length_147"] for c in stats.values())
    changed = sum(c["length_147"] > 0 for c in stats.values())
    print(f"Signac counters agree after the explicit boundary difference. "
          f"Length 147 affected {boundary:,} fragment rows in {changed:,} barcodes.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("binary", "fragments", "cache", "sizes", "peaks", "tss"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--signac-group-source", type=Path, help="Path to Signac 1.17.1 src/group.cpp")
    args = parser.parse_args()
    sizes = {contig: int(length) for contig, length in lines(args.sizes)}
    sites, exposure = tss_windows(args.tss, sizes)
    stats, profiles, lengths = compute(args.fragments, peak_union(args.peaks), sites)
    if not stats or not all(profiles[label] for label in WINDOWS):
        raise ValueError("The input must contain fragments and usable TSS insertion events")
    with TemporaryDirectory(prefix="kira-atac-qc-") as tmp:
        scratch = Path(tmp)
        for label, (radius, flank_start, flank_end) in WINDOWS.items():
            out = scratch / label
            subprocess.run(
                [args.binary.resolve(strict=True), "qc", "--input", args.cache,
                 "--sizes", args.sizes, "--peaks", args.peaks, "--tss", args.tss,
                 "--tss-center-radius", str(radius), "--tss-flank-start", str(flank_start),
                 "--tss-flank-end", str(flank_end), "--out", out], check=True
            )
            compare(out, stats, profiles[label], lengths, exposure[label], label)
            mode = "signac-fast" if label == "signac_fast" else "archr"
            out = scratch / mode
            subprocess.run(
                [args.binary.resolve(strict=True), "qc", "--input", args.cache,
                 "--sizes", args.sizes, "--peaks", args.peaks, "--tss", args.tss,
                 "--qc-profile", mode, "--out", out], check=True
            )
            compare(out, stats, profiles[label], lengths, exposure[label], label,
                    signac=mode == "signac-fast")
        if args.signac_group_source:
            compare_signac(args.signac_group_source.resolve(strict=True), args.fragments, stats, scratch)


if __name__ == "__main__":
    main()
