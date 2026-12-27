#!/usr/bin/env python3
"""Test sequence covariate bias on authentic peak intervals and reference bases."""

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
import gzip
import json
from math import isclose, log2, sqrt
from pathlib import Path
from random import Random
import re
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import hypergeom

from check_peak_replicates import bed


PANEL = {
    "SP1_core": r"GGGCGG|CCGCCC",
    "AP1_core": r"TGA[CG]TCA",
    "ETS_core": r"[AC]GGAA[AG]|[CT]TTCC[GT]",
    "absent_control": r"(?!)",
}


def regions(path, sequence_json):
    dna = sequence_json["dna"].upper()
    start = sequence_json["start"]
    if len(dna) != sequence_json["end"] - start:
        raise ValueError("reference sequence length disagrees with declared interval")
    features = []
    for chrom, left, right in sorted(bed(path)):
        if chrom != sequence_json["chrom"] or left < start or right > start + len(dna):
            continue
        bases = dna[left - start:right - start]
        if re.search(r"[^ACGT]", bases):
            continue
        if features and features[-1][1] > left:
            raise ValueError("this validation requires non-overlapping peak regions")
        features.append((left, right, bases))
    return features


def count_cut_sites(path, chrom, features):
    starts = [row[0] for row in features]
    counts = Counter()
    excess = Counter()
    with gzip.open(path, "rt") as fragments:
        for record in fragments:
            if not record.startswith(chrom + "\t"):
                continue
            _, left, right, _, support, *_ = record.split("\t")
            extra = int(support) - 1
            if extra < 0:
                raise ValueError("fragment support must be positive")
            for cut in [int(left), int(right) - 1]:
                i = bisect_right(starts, cut) - 1
                if i >= 0 and cut < features[i][1]:
                    counts[i] += 1
                    excess[i] += extra
    return counts, excess


def exact_tail(strata, occurrences, selected):
    pmf = np.array([1.0])
    for indices in strata.values():
        hits = sum(i in occurrences for i in indices)
        draws = sum(i in selected for i in indices)
        if draws:
            pdf = hypergeom.pmf(np.arange(draws + 1), len(indices), hits, draws)
            pmf = np.convolve(pmf, pdf)
    return float(np.sum(pmf[len(selected & occurrences):]))


def read_result(path):
    with path.open() as stream:
        return {row["motif_id"]: row for row in csv.DictReader(stream, delimiter="\t")}


def verify(args, root):
    reference = json.loads(args.reference.read_bytes())
    features = regions(args.peaks, reference)
    cuts, excess = count_cut_sites(args.fragments, reference["chrom"], features)
    all_ids = range(len(features))
    gc = [(bases.count("G") + bases.count("C")) / len(bases) for _, _, bases in features]
    strata, selected = defaultdict(list), set()
    rng = Random(2128)
    for i, (left, right, _) in enumerate(features):
        strata[min(9, int(gc[i] * 10)), (right - left - 1) // 500,
               int(log2(1 + cuts[i]) / 2)].append(i)
    # Deliberately select labels by GC stratum, before scanning motifs.
    for (gc_bin, _, _), members in sorted(strata.items()):
        if gc_bin >= 5 and len(members) > 1:
            selected.update(rng.sample(members, max(1, len(members) // 3)))
    if args.excess_support:
        # Choose the upper quartile by extra supporting pairs per observed cut.
        # The test panel and the matched strata are unchanged.
        from fractions import Fraction
        ratios = {i: Fraction(excess[i], cuts[i]) for i in all_ids if cuts[i]}
        if not ratios:
            raise ValueError("no observed insertions")
        threshold = sorted(ratios.values())[3 * len(ratios) // 4]
        selected = {i for i, ratio in ratios.items() if ratio >= threshold}
        if threshold <= 0 or len(selected) == len(features):
            raise ValueError("no variation in measured excess support")
        print(f"Support threshold {threshold}, total cuts {sum(cuts.values())}, extra {sum(excess.values())}")
        # Exclude entire strata without an eligible control from both tests.
        excluded = {i for members in strata.values() if set(members) <= selected for i in members}
        print(f"Excluded {len(excluded)} peaks from strata with no controls")
        selected -= excluded
        all_ids = [i for i in all_ids if i not in excluded]
        strata = {key: ids for key, ids in strata.items() if not excluded.intersection(ids)}
    if len(selected) < 10:
        raise ValueError("insufficient selected real peaks for the predeclared design")
    occurrences = {motif: {i for i, (_, _, dna) in enumerate(features) if i in all_ids and re.search(expr, dna)}
                   for motif, expr in PANEL.items()}
    (root / "background").write_text("".join(f"{i}\n" for i in all_ids))
    (root / "selected").write_text("".join(f"{i}\n" for i in sorted(selected)))
    (root / "panel").write_text("".join(f"{m}\n" for m in PANEL))
    (root / "occurrences").write_text("peak_id\tmotif_id\n" + "".join(
        f"{i}\t{m}\n" for m, members in occurrences.items() for i in sorted(members)))
    (root / "covariates").write_text("peak_id\tgc\twidth\taccessibility\tmappability\tpromoter\n"
        + "".join(f"{i}\t{gc[i]}\t{right-left}\t{cuts[i]}\t1\t0\n"
                  for i, (left, right, _) in enumerate(features) if i in all_ids))
    command = [args.binary.resolve(), "motif-enrichment", "--background", "background",
               "--selected", "selected", "--occurrences", "occurrences", "--motif-universe", "panel"]
    subprocess.run([*command, "--out", "classic.tsv"], cwd=root, check=True)
    subprocess.run([*command, "--out", "matched.tsv", "--peak-covariates", "covariates",
                    "--balance-out", "balance.tsv", "--accessibility-log2-bin", "2",
                    "--seed", "93", "--permutations", str(args.permutations)],
                   cwd=root, check=True)
    classic, matched = read_result(root / "classic.tsv"), read_result(root / "matched.tsv")
    report = {}
    for motif, members in occurrences.items():
        hits = len(members & selected)
        fisher = float(hypergeom.sf(hits - 1, len(all_ids), len(members), len(selected)))
        conditional = exact_tail(strata, members, selected)
        observed = float(matched[motif]["p_value"])
        assert isclose(float(classic[motif]["p_value"]), fisher, rel_tol=2e-8, abs_tol=1e-12)
        tolerance = 6 * sqrt(conditional * (1 - conditional) / args.permutations)
        assert abs(observed - conditional) <= tolerance + 2 / (args.permutations + 1), motif
        report[motif] = {"occurrences": len(members), "classic_p": fisher,
                         "conditional_exact_p": conditional, "conditional_cli_p": observed}
    assert matched["absent_control"]["q_value"] == "1"
    print(json.dumps({"reference": reference["genome"],
                      "region": [reference["chrom"], reference["start"], reference["end"]],
                      "features": len(all_ids), "selected": len(selected),
                      "motifs": report}, indent=2))
    print((root / "balance.tsv").read_text(), end="")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("binary", "fragments", "peaks", "reference"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--excess-support", action="store_true", help="Select by observed duplicate support")
    parser.add_argument("--permutations", type=int, default=19999)
    args = parser.parse_args()
    if args.permutations < 1:
        parser.error("--permutations must be positive")
    with TemporaryDirectory(prefix="atac-motif-bias-") as work:
        verify(args, Path(work))


if __name__ == "__main__":
    main()
