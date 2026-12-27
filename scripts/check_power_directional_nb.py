#!/usr/bin/env python3
"""Check prespecified one-sided paired NB tests against SciPy and simulated truth."""

import argparse
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from scipy.stats import t

from check_differential import write_inputs
from check_differential_calibration import SCENARIOS, aggregate, generate
from check_nb_references import metrics, number, read_table
from check_power_paired_nb import adjusted_p


def run(binary, root, seed, alternative):
    observations, counts, exposure, effects = generate(SCENARIOS[2], seed, alternative)
    pseudobulk, samples = write_inputs(root, observations, counts, exposure)
    family = {f"peak{i}" for i, row in enumerate(zip(*counts, strict=True))
              if sum(value > 0 for value in row) >= 4}
    signal = {f"peak{i}" for i, is_active in enumerate(effects) if is_active}
    command = [
        binary, "differential", "--allow-legacy", "--input", pseudobulk,
        "--metadata", samples, "--contrast", "condition,treated,control",
        "--method", "negative-binomial", "--paired", "--exposure-column", "exposure",
        "--min-nonzero-samples", "4", "--out", "-",
    ]
    matrices = {
        direction: read_table(subprocess.check_output(
            [*command, "--nb-alternative", direction], text=True, stderr=subprocess.PIPE,
        ))
        for direction in ("two-sided", "greater", "less")
    }
    if any(rows.keys() != family for rows in matrices.values()):
        raise ValueError("direction changed the tested family")
    for key, row in matrices["two-sided"].items():
        for direction, rows in matrices.items():
            candidate = rows[key]
            label = "quasi-likelihood" + ("" if direction == "two-sided" else "-" + direction)
            if candidate["nb_test"] != label:
                raise ValueError("Missing NB direction label")
            for field in ("likelihood_ratio", "log2_rate_ratio", "fit_status", "denominator_df"):
                if candidate[field] != row[field]:
                    raise ValueError(f"{direction} changed the fit for {key}: {field}")
            if row["p_value"] == "NA":
                if candidate["p_value"] != "NA":
                    raise ValueError(f"{direction} changed availability for {key}")
                continue
            signed = math.copysign(math.sqrt(float(row["test_statistic"])),
                                   float(row["log2_rate_ratio"]))
            df = float(row["denominator_df"])
            if direction == "two-sided":
                expected = 2 * t.sf(abs(signed), df)
            elif direction == "greater":
                expected = t.sf(signed, df)
            else:
                expected = t.cdf(signed, df)
            if not math.isclose(float(candidate["p_value"]), expected,
                                rel_tol=2e-8, abs_tol=1e-12):
                raise ValueError(f"{direction} p-value disagrees with SciPy for {key}: {candidate}, {expected}")
    results = {}
    for direction, rows in matrices.items():
        p_values = {key: number(row["p_value"]) for key, row in rows.items()}
        expected_q = adjusted_p(p_values, family)
        for key, p_value in p_values.items():
            actual_q = number(rows[key]["q_value"])
            if p_value is None:
                if actual_q is not None:
                    raise ValueError(f"{direction} q-value without p-value for {key}")
            elif actual_q is None or not math.isclose(
                    actual_q, expected_q[key], rel_tol=1e-12, abs_tol=1e-15):
                raise ValueError(f"{direction} q-value differs from whole-family BH for {key}")
        results[direction] = metrics(p_values, signal, family)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--replicates", type=int, default=8)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("expected a positive replicate count")
    binary = args.binary.resolve(strict=True)
    with TemporaryDirectory(prefix="kira-atac-directional-") as directory:
        root = Path(directory)
        panels = {}
        for alternative in (False, True):
            name = "positive_effects" if alternative else "global_null"
            receipts = [
                run(binary, root / name / str(i), 90_053 + i * 151 + 20000 * int(alternative),
                    alternative)
                for i in range(args.replicates)
            ]
            panels[name] = {
                direction: {
                    **aggregate([row[direction] for row in receipts]),
                    "cohorts_with_false_calls": sum(
                        row[direction]["false_discoveries"] > 0 for row in receipts),
                }
                for direction in receipts[0]
            }
    print(json.dumps({"replicates": args.replicates, "scenarios": panels}, indent=2))


if __name__ == "__main__":
    main()
