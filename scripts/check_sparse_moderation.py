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


def cohort(binary, root, seed, mixed):
    design, counts, exposure, effects = generate(SCENARIOS[2], seed, mixed)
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
    results = {}
    for method, options in (
        ("original", []),
        ("moderated", ["--nb-test", "moderated-ql"]),
        ("guarded", ["--nb-test", "moderated-ql", "--nb-donor-guard"]),
    ):
        rows = read_table(subprocess.check_output(command + options, text=True,
                                                  stderr=subprocess.PIPE))
        if rows.keys() != family:
            raise ValueError(f"{method} changed the hypothesis family at seed {seed}")
        p = {k: number(row["p_value"]) for k, row in rows.items()}
        for key, reference in adjusted_p(p, family).items():
            q = number(rows[key]["q_value"])
            if ((p[key] is None) != (q is None) or
                    (q is not None and not math.isclose(q, reference, rel_tol=1e-12, abs_tol=1e-15))):
                raise ValueError(f"{method} disagrees with BH for {key} at seed {seed}")
        results[method] = metrics(p, signal, family)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    output = {}
    with TemporaryDirectory() as directory:
        for mixed, label in ((False, "null"), (True, "mixed")):
            runs = [cohort(args.binary.resolve(strict=True), Path(directory) / label / str(i),
                           50391 + 101 * i + 10000 * int(mixed), mixed) for i in range(8)]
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
