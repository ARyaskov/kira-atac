#!/usr/bin/env python3
"""Verify the negative binomial CLI against R/MASS and a seeded cohort."""

import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import random
import subprocess
from tempfile import TemporaryDirectory


R_REFERENCE = """
suppressPackageStartupMessages(library(MASS))
options(digits = 17)
y <- c(61,114,43,81,71,124,154,251,182,296,138,247)
donor <- factor(rep(1:6, each = 2))
treated <- rep(0:1, 6)
batch <- factor(c(0,1,1,0,0,1,1,0,0,1,1,0))
z <- c(0,1,1,2,2,1,2,4,4,5,5,3)
exposure <- c(100,110,80,95,110,120,98,105,120,125,105,115)
null <- glm(y ~ donor + batch + z + offset(log(exposure)),
            family = negative.binomial(10),
            control = glm.control(epsilon = 1e-10, maxit = 100))
full <- update(null, . ~ . + treated)
stopifnot(full$converged, null$converged)
lr <- deviance(null) - deviance(full)
cat(as.character(getRversion()), "\\n", as.character(packageVersion("MASS")), "\\n", sep = "")
write(c(coef(full)[["treated"]] / log(2), lr, pchisq(lr, 1, lower.tail = FALSE)),
      stdout(), ncolumns = 1)
"""


def write_inputs(root, observations, columns, exposure):
    folder = root / "pseudobulk" / "counts"
    folder.mkdir(parents=True)
    features = [f"peak{i}" for i in range(len(columns[0]))]
    group_ids = [f"group{i}" for i in range(len(columns))]
    (folder / "peaks.bed").write_text(
        "".join(
            f"chr1\t{i * 100}\t{i * 100 + 100}\t{name}\n"
            for i, name in enumerate(features)
        ),
        encoding="ascii",
    )
    with gzip.open(folder / "features.tsv.gz", "wt", encoding="ascii") as stream:
        stream.writelines(f"{name}\t{name}\tPeaks\n" for name in features)
    with gzip.open(folder / "barcodes.tsv.gz", "wt", encoding="ascii") as stream:
        stream.writelines(f"{group}\n" for group in group_ids)
    with gzip.open(folder / "matrix.mtx.gz", "wt", encoding="ascii") as stream:
        entries = sum(bool(value) for col in columns for value in col)
        stream.write("%%MatrixMarket matrix coordinate integer general\n")
        stream.write(f"{len(features)} {len(columns)} {entries}\n")
        for i, column in enumerate(columns, start=1):
            for j, value in enumerate(column, start=1):
                if value:
                    stream.write(f"{j} {i} {value}\n")
    groups = folder.parent / "groups.tsv"
    with groups.open("w", encoding="ascii") as stream:
        stream.write("group_id\tsample_id\tcell_count\n")
        stream.writelines(f"{group}\tsample{i}\t1\n" for i, group in enumerate(group_ids))
    samples = root / "samples.tsv"
    with samples.open("w", encoding="ascii") as stream:
        stream.write("sample_id\tcondition\tdonor_id\tbatch\tz\texposure\n")
        for i, ((treated, donor, batch, z), size) in enumerate(
            zip(observations, exposure, strict=True)
        ):
            condition = "treated" if treated else "control"
            stream.write(f"sample{i}\t{condition}\t{donor}\t{batch}\t{z}\t{size}\n")
    return folder.parent, samples


def run_cli(binary, root, observations, columns, exposure, options=()):
    inputs, samples = write_inputs(root, observations, columns, exposure)
    result = root / "result.tsv"
    subprocess.run(
        [
            binary, "differential", "--allow-legacy", "--input", inputs, "--metadata", samples,
            "--contrast", "condition,treated,control", "--method", "negative-binomial",
            "--exposure-column", "exposure", "--out", result, *options,
        ],
        check=True,
    )
    with result.open(encoding="ascii") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    feature_ids = [r["feature_id"] for r in rows]
    if feature_ids != [f"peak{i}" for i in range(len(columns[0]))]:
        raise ValueError("unexpected CLI feature identities")
    if any(row["fit_status"] != "converged" for row in rows):
        raise ValueError("a control fit did not converge")
    return rows


def compare_mass(binary, root):
    counts = [61, 114, 43, 81, 71, 124, 154, 251, 182, 296, 138, 247]
    batch = [0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0]
    numeric = [0, 1, 1, 2, 2, 1, 2, 4, 4, 5, 5, 3]
    exposure = [100, 110, 80, 95, 110, 120, 98, 105, 120, 125, 105, 115]
    observations = [
        (i % 2, i // 2, b, z)
        for i, (b, z) in enumerate(zip(batch, numeric, strict=True))
    ]
    observed = run_cli(
        binary, root, observations, list(zip(counts, exposure, strict=True)), exposure,
        ["--paired", "--covariate", "z", "--dispersion", "0.1"],
    )
    receipt = subprocess.check_output(
        ["Rscript", "--vanilla", "-e", R_REFERENCE], text=True
    ).splitlines()
    r_version, mass_version, *values = receipt
    fields = ("log2_rate_ratio", "likelihood_ratio", "p_value")
    mass = dict(zip(fields, map(float, values), strict=True))
    actual = {field: float(observed[0][field]) for field in fields}
    for field in fields:
        if not math.isclose(actual[field], mass[field], rel_tol=1e-7, abs_tol=1e-9):
            raise ValueError(f"{field} differs from R/MASS: {actual[field]} vs {mass[field]}")
    if float(observed[1]["p_value"]) <= 0.99999:
        raise ValueError("response proportional to exposure should have p near one")
    return {"r": r_version, "mass": mass_version, "expected": mass, "observed": actual}


def poisson(rate, rng):
    """Generate Poisson draws by summing independent increments."""
    count = 0
    while rate > 0:
        part = min(rate, 20.0)
        limit = math.exp(-part)
        product = rng.random()
        while product > limit:
            count += 1
            product *= rng.random()
        rate -= part
    return count


def simulate_cohort(binary, root):
    seed = 6227
    rng = random.Random(seed)
    n = 24
    n_null = 200
    n_signal = 200
    observations = [(i % 2, i, (i // 2) % 2, 0) for i in range(n)]
    exposure = [rng.randint(800, 2000) for _ in range(n)]
    rates = [rng.uniform(0.02, 0.08) for _ in range(n_null + n_signal)]
    columns = []
    for i, (treated, _, batch, _) in enumerate(observations):
        column = []
        for j, rate in enumerate(rates):
            fold_change = 2 if j >= n_null and treated else 1
            mean = exposure[i] * rate * (1 + 0.3 * batch) * fold_change
            column.append(poisson(rng.gammavariate(10, mean / 10), rng))
        columns.append(column)
    results = run_cli(binary, root, observations, columns, exposure)
    nominal_false = sum(float(row["p_value"]) <= 0.05 for row in results[:n_null])
    adjusted_false = sum(float(row["q_value"]) <= 0.05 for row in results[:n_null])
    adjusted_true = sum(float(row["q_value"]) <= 0.05 for row in results[n_null:])
    # Wide bounds catch gross failures in the fixed simulation.
    if not 2 <= nominal_false <= 24 or adjusted_true < 160 or adjusted_false > 24:
        raise ValueError("the seeded cohort missed its null or signal checks")
    return {
        "seed": seed,
        "samples": n,
        "null_features": n_null,
        "signal_features": n_signal,
        "nominal_false": nominal_false,
        "adjusted_false": adjusted_false,
        "adjusted_true": adjusted_true,
        "median_dispersion": sorted(float(row["dispersion"]) for row in results)[len(results) // 2],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    with TemporaryDirectory(prefix="kira-atac-differential-") as temp:
        root = Path(temp)
        receipt = {
            "fixed_dispersion": compare_mass(binary, root / "mass"),
            "estimated_dispersion": simulate_cohort(binary, root / "simulation"),
        }
    print(json.dumps(receipt, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
