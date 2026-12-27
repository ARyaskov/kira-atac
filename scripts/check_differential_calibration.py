#!/usr/bin/env python3
"""Compare differential tests across simulated independent and paired ATAC cohorts."""

import argparse
import csv
from dataclasses import dataclass
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from check_differential import write_inputs


@dataclass(frozen=True)
class Scenario:
    name: str
    control: int
    treated: int
    sparse: bool
    paired: bool
    unequal_depth: bool


SCENARIOS = (
    Scenario("balanced", 12, 12, False, False, False),
    Scenario("imbalanced-depth", 14, 4, False, False, True),
    Scenario("sparse-paired", 8, 8, True, True, False),
)


def generate(scenario, seed, alternative):
    generator = np.random.default_rng(seed)
    n = scenario.control + scenario.treated
    treated = np.r_[np.zeros(scenario.control, dtype=int), np.ones(scenario.treated, dtype=int)]
    donors = (
        np.tile(np.arange(scenario.control), 2) if scenario.paired else np.arange(n)
    )
    batch = np.zeros(n, dtype=int) if scenario.paired else np.arange(n) % 2
    exposure = generator.lognormal(np.log(1_000.0), 0.22, size=n)
    if scenario.unequal_depth:
        exposure[treated == 1] *= 12.0
    rates = np.geomspace(0.0008, 0.018, 160) if scenario.sparse else np.geomspace(0.008, 0.2, 160)
    alternative_ix = np.zeros(len(rates), dtype=bool)
    if alternative:
        alternative_ix[::4] = True
    trend = 0.08 + 0.14 * np.exp(-1.5 * np.linspace(0, 1, len(rates)))
    pair_effect = generator.lognormal(0.0, 0.35, size=(max(donors) + 1, len(rates)))
    means = exposure[:, None] * rates[None, :]
    if scenario.paired:
        means *= pair_effect[donors]
    means *= 1.0 + 0.3 * batch[:, None]
    means *= 1.0 + treated[:, None] * alternative_ix[None, :]
    counts = generator.poisson(generator.gamma(1.0 / trend, scale=means * trend))
    observations = list(zip(treated, donors, batch, np.zeros(n), strict=True))
    return observations, counts.tolist(), exposure.tolist(), alternative_ix


def analyze(binary, root, scenario, seed, alternative):
    observations, counts, exposure, signal = generate(scenario, seed, alternative)
    pseudobulk, samples = write_inputs(root, observations, counts, exposure)
    arguments = [
        binary, "differential", "--allow-legacy", "--input", pseudobulk,
        "--metadata", samples, "--contrast", "condition,treated,control",
        "--method", "negative-binomial", "--exposure-column", "exposure",
        "--min-nonzero-samples", "4", "--out", "-",
    ]
    if scenario.paired:
        arguments.append("--paired")
    measured = {}
    for method in ("quasi-likelihood", "lrt"):
        output = subprocess.run(
            arguments + ["--nb-test", method],
            check=True, text=True, capture_output=True,
        )
        rows = list(csv.DictReader(output.stdout.splitlines(), delimiter="\t"))
        converged = [row for row in rows if row["fit_status"] == "converged"]
        p, q = ([float(row[col]) for row in converged] for col in ("p_value", "q_value"))
        if any(not (0.0 <= a <= b <= 1.0) for a, b in zip(p, q, strict=True)):
            raise ValueError("invalid p or BH q value")
        null = [not signal[int(row["feature_id"][4:])] for row in converged]
        false = sum(n and x <= 0.05 for n, x in zip(null, q, strict=True))
        true = sum(not n and x <= 0.05 for n, x in zip(null, q, strict=True))
        measured[method] = {
            "tested": len(converged),
            "failed_or_boundary": len(rows) - len(converged),
            "null_tests": sum(null),
            "nominal_false": sum(n and x <= 0.05 for n, x in zip(null, p, strict=True)),
            "false_discoveries": false,
            "true_discoveries": true,
            "true_hypotheses": int(sum(signal)),
            "false_discovery_proportion": false / max(1, false + true),
        }
    return measured


def aggregate(receipts):
    totals = {key: sum(row[key] for row in receipts) for key in receipts[0]}
    mean_fdp = totals.pop("false_discovery_proportion") / len(receipts)
    return {
        **totals,
        "mean_false_discovery_proportion": mean_fdp,
        "nominal_null_rate": totals["nominal_false"] / max(1, totals["null_tests"]),
        "power_for_all_simulated_effects": totals["true_discoveries"] / max(1, totals["true_hypotheses"]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--replicates", type=int, default=8)
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    result = {}
    with TemporaryDirectory(prefix="kira-atac-calibration-") as directory:
        root = Path(directory)
        for scenario_i, scenario in enumerate(SCENARIOS):
            for alternative in (False, True):
                name = scenario.name + ("-mixed" if alternative else "-null")
                receipt = [
                    analyze(
                        binary, root / name / str(rep), scenario,
                        seed=1357 + 10_000 * scenario_i + rep,
                        alternative=alternative,
                    )
                    for rep in range(args.replicates)
                ]
                result[name] = {
                    method: aggregate([run[method] for run in receipt])
                    for method in receipt[0]
                }
    print(json.dumps({"cohorts_per_scenario": args.replicates, "scenarios": result}, indent=2))


if __name__ == "__main__":
    main()
