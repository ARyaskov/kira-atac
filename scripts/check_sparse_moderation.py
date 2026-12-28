"""Regression panel for two-sided power at the original sparse paired seeds."""

import argparse
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from check_differential import write_inputs
from check_differential_calibration import SCENARIOS, aggregate, generate
from check_nb_references import metrics, number, read_table
from check_power_paired_nb import adjusted_p


def input_panel(binary, root, seed, mixed):
    design, counts, exposure, effects = generate(SCENARIOS[2], seed, mixed)
    # Donor IDs must be globally distinct between independent cohorts.
    design = [(t, f"seed{seed}-{donor}", b, z) for t, donor, b, z in design]
    bundle, samples = write_inputs(root, design, counts, exposure)
    family = {f"peak{i}" for i, row in enumerate(zip(*counts, strict=True))
              if sum(x > 0 for x in row) >= 4}
    signal = {f"peak{i}" for i, active in enumerate(effects) if active}
    command = [
        binary, "differential", "--allow-legacy", "--input", bundle,
        "--metadata", samples, "--contrast", "condition,treated,control",
        "--method", "negative-binomial", "--paired", "--exposure-column", "exposure",
        "--min-nonzero-samples", "4", "--out", "-",
    ]
    return command, family, signal


def cohort(binary, root, seed, mixed, reference):
    command, family, signal = input_panel(binary, root, seed, mixed)
    results = {}
    guarded = None
    for method, options in (
        ("original", []),
        ("moderated", ["--nb-test", "moderated-ql"]),
        ("guarded", ["--nb-test", "moderated-ql", "--nb-donor-guard"]),
        ("gated", ["--nb-test", "moderated-ql", "--nb-donor-guard",
                   "--nb-null-reference", reference]),
    ):
        rows = read_table(subprocess.check_output(command + options, text=True,
                                                  stderr=subprocess.PIPE))
        if rows.keys() != family:
            raise ValueError(f"{method} changed the hypothesis family at seed {seed}")
        p = {k: number(row["p_value"]) for k, row in rows.items()}
        gate = 0.0
        if method == "gated":
            gates = {float(row["cohort_p_value"]) for row in rows.values()}
            if len(gates) != 1 or p != guarded:
                raise ValueError("Cohort calibration changed raw probabilities or varied by peak")
            gate = gates.pop()
        elif method == "guarded":
            guarded = p
        for key, expected in adjusted_p(p, family).items():
            q = number(rows[key]["q_value"])
            if ((p[key] is None) != (q is None) or
                    (q is not None and not math.isclose(q, max(gate, expected), rel_tol=1e-12, abs_tol=1e-15))):
                raise ValueError(f"{method} disagrees with BH for {key} at seed {seed}")
        result = metrics(p, signal, family)
        if gate > 0.05:
            # Nominal p-value diagnostics stay unchanged. No BH discovery survives.
            result.update(true_discoveries=0, false_discoveries=0,
                          false_discovery_proportion=0.0)
        results[method] = result
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    output = {}
    with TemporaryDirectory() as directory:
        controls = Path(directory) / "controls.jsonl"
        with controls.open("x") as stream:
            for seed in range(81000, 81300):
                with TemporaryDirectory(dir=directory) as tmp:
                    cmd, _, _ = input_panel(args.binary, Path(tmp), seed, False)
                    stream.write(subprocess.check_output(
                        cmd + ["--nb-test", "moderated-ql", "--nb-donor-guard", "--nb-null-summary"],
                        text=True, stderr=subprocess.PIPE))
        for mixed, label in ((False, "null"), (True, "mixed")):
            runs = [cohort(args.binary.resolve(strict=True), Path(directory) / label / str(i),
                           50391 + 101 * i + 10000 * int(mixed), mixed, controls) for i in range(8)]
            output[label] = {key: aggregate([run[key] for run in runs]) for key in runs[0]}
    print(json.dumps(output, indent=2))
    for method, result in output["mixed"].items():
        if result["true_hypotheses"] != 320 or result["unavailable"]:
            raise ValueError(f"{method} failed to cover the sparse mixed panel")
        if result["false_discoveries"] or output["null"][method]["false_discoveries"]:
            raise ValueError(f"{method} introduced a false discovery on the fixed panel")
        if method != "original" and result["true_discoveries"] < 100:
            raise ValueError(f"{method} lost power on the fixed sparse panel")


if __name__ == "__main__":
    main()
