#!/usr/bin/env python3
"""Measure paired NB recovery and false discoveries on a held-out seed panel."""

import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from check_differential import write_inputs
from check_differential_calibration import SCENARIOS, aggregate, generate
from check_nb_references import R_REFERENCE, metrics, number, read_table


def adjusted_p(p_values, family):
    """Reference backwards cumulative minimum over the complete tested family."""
    ordered = sorted(family, key=lambda key: (p_values[key] is None, p_values[key] or 0))
    adjusted = {}
    bound = 1.0
    for rank, key in reversed(list(enumerate(ordered, 1))):
        value = p_values[key] if p_values[key] is not None else 1.0
        bound = min(bound, len(family) * value / rank)
        adjusted[key] = bound
    return adjusted


def run(binary, baseline, root, r_script, seed, alternative):
    scenario = SCENARIOS[2]
    design, counts, exposure, effects = generate(scenario, seed, alternative)
    bundle, samples = write_inputs(root, design, counts, exposure)
    features = {f"peak{i}": row for i, row in enumerate(zip(*counts, strict=True))
                if sum(value > 0 for value in row) >= 4}
    family = set(features)
    signal = {f"peak{i}" for i, active in enumerate(effects) if active}
    cells_per_condition = scenario.control

    command = [
        "differential", "--allow-legacy", "--input", bundle, "--metadata", samples,
        "--contrast", "condition,treated,control", "--method", "negative-binomial",
        "--paired", "--exposure-column", "exposure", "--min-nonzero-samples", "4",
        "--out", "-",
    ]
    results = {}
    statuses = {}
    for label, program in (("kira_previous", baseline), ("kira_current", binary)):
        kira = read_table(subprocess.check_output([program, *command], text=True,
                                                  stderr=subprocess.PIPE))
        if kira.keys() != family:
            raise ValueError(f"{label} disagrees with the expected hypothesis family")
        p_values = {key: number(row["p_value"]) for key, row in kira.items()}
        reference_q = adjusted_p(p_values, family)
        for key, row in kira.items():
            observed_q = number(row["q_value"])
            if (p_values[key] is None) != (observed_q is None):
                raise ValueError(f"{label} reported q without p or p without q for {key}")
            if observed_q is not None and not math.isclose(
                    observed_q, reference_q[key], rel_tol=1e-12, abs_tol=1e-15):
                raise ValueError(f"{label} q differs from whole-family BH for {key}")
            if label == "kira_current" and observed_q is not None:
                feature_counts = features[key]
                active = sum(a > 0 or b > 0 for a, b in zip(
                    feature_counts[:cells_per_condition], feature_counts[cells_per_condition:],
                    strict=True))
                if float(row["denominator_df"]) != active - 1 + 10:
                    raise ValueError(f"incorrect paired QL denominator df for {key}")
        results[label] = metrics(p_values, signal, family)
        statuses[label] = Counter(row["fit_status"] for row in kira.values())

    with (root / "reference_counts.tsv").open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["id", *(f"group{i}" for i in range(len(design)))])
        for key, counts in features.items():
            writer.writerow([key, *counts])
    versions = subprocess.check_output(
        ["Rscript", "--vanilla", r_script, root, "paired", "estimated"],
        stderr=subprocess.PIPE, text=True,
    ).strip().splitlines()
    oracle = read_table((root / "reference_estimated.tsv").read_text())
    if oracle.keys() != family:
        raise ValueError("Bioconductor references changed the hypothesis family")
    for label, field in (("edgeR", "edge_p"), ("DESeq2", "de_p")):
        results[label] = metrics({key: number(row[field]) for key, row in oracle.items()},
                                 signal, family)
    return versions, results, statuses


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--replicates", type=int, default=8)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("expected a positive replicate count")
    output = {}
    with TemporaryDirectory(prefix="kira-atac-power-") as directory:
        root = Path(directory)
        reference = root / "reference.R"
        reference.write_text(R_REFERENCE)
        for alternative in (False, True):
            name = "mixed" if alternative else "global_null"
            runs = [
                run(args.binary.resolve(strict=True), args.baseline.resolve(strict=True),
                    root / name / str(i), reference, 50_391 + 101 * i + 10000 * int(alternative),
                    alternative)
                for i in range(args.replicates)
            ]
            panel = {}
            for method in runs[0][1]:
                receipts = [row[1][method] for row in runs]
                panel[method] = aggregate(receipts)
                panel[method]["cohorts_with_false_calls"] = sum(
                    receipt["false_discoveries"] > 0 for receipt in receipts)
            for method in runs[0][2]:
                panel[method]["status"] = dict(sum((row[2][method] for row in runs), Counter()))
            output[name] = panel
    print(json.dumps({
        "versions": dict(zip(("edgeR", "DESeq2", "R"), runs[0][0], strict=True)),
        "replicates": args.replicates,
        "held_out_sparse_paired": output,
    }, indent=2))


if __name__ == "__main__":
    main()
