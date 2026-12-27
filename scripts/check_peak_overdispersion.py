#!/usr/bin/env python3
"""Compare the local peak CLI with SciPy and quantify held-out calibration."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.stats import betabinom

from calibrate_peak_background import HEADER, scores


def verify_cli(root, binary):
    (root / "sizes").write_text("chr1\t1000\n")
    (root / "fragments").write_text("".join(
        f"chr1\t{start}\t{start+2}\tcell{i}\t1\n"
        for i, start in enumerate([250] * 10 + [410] * 20)))
    command = [binary, "call-peaks", "--input", "fragments", "--sizes", "sizes",
               "--adjusted-fragments", "--method", "local", "--peak-boundaries", "tested",
               "--bin-size", "100", "--background-radius", "200", "--max-q", "1"]
    for rho in (0.001, 0.05, 0.3, 0.9):
        out = f"calls-{rho}.bed"
        subprocess.run([*command, "--background-rho", str(rho), "--out", out],
                       cwd=root, check=True)
        rows = [line.split("\t") for line in (root / out).read_text().splitlines()]
        row, = [row for row in rows if row[:3] == ["chr1", "400", "500"]]
        assert int(row[4]) == 40
        a, b = np.array([0.2, 0.8]) * ((1 - rho) / rho)
        tail = np.exp(betabinom.logpmf(np.arange(20, 31), 30, a, b)).sum()
        kl = (2 / 3) * np.log((2 / 3) / 0.2) + (1 / 3) * np.log((1 / 3) / 0.8)
        expected = 2 * max(np.exp(-30 * kl), tail)
        if not np.isclose(float(row[5]), expected, atol=5e-14, rtol=1e-8):
            raise ValueError(f"rho={rho}: observed {row[5]} expected {expected}")


def panel(path, chrom, draws):
    with path.open("w") as handle:
        print(*HEADER, sep="\t", file=handle)
        for i, x in enumerate(draws):
            print(chrom, i * 2500, (i + 1) * 2500, 100, x, 0.2, sep="\t", file=handle)


def verify_holdout(root):
    rng = np.random.default_rng(960235)
    rho = 0.05
    alpha, beta = np.array([0.2, 0.8]) * ((1 - rho) / rho)
    for name, chrom in (("training", "chr1"), ("holdout", "chr2")):
        draws = rng.binomial(100, rng.beta(alpha, beta, 5000))
        panel(root / name, chrom, draws)
    calibrator = Path(__file__).with_name("calibrate_peak_background.py")
    command = [sys.executable, calibrator, "training", "holdout"]
    report = json.loads(subprocess.check_output(command, cwd=root, text=True))
    assert abs(report["rho"] - rho) < 0.004, report
    assert report["holdout"]["0.01"]["nominal_hits"] > 250, report
    assert 0 < report["holdout"]["0.01"]["adjusted_hits"] < 75, report

    beta_shape = (1 - rho) / (2 * rho)
    alt = rng.binomial(100, rng.beta(beta_shape, beta_shape, 5000))
    nominal, adjusted = scores(100, alt, 0.2, report["rho"])
    report["alternative_power_at_0.01"] = {
        "nominal": float(np.mean(nominal <= 0.01)),
        "adjusted": float(np.mean(adjusted <= 0.01)),
    }
    panel(root / "holdout", "chr1", [20, 25])
    failure = subprocess.run(command, cwd=root, capture_output=True, text=True)
    assert failure.returncode != 0 and "disjoint contigs" in failure.stderr
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        verify_cli(root, args.binary.resolve())
        print(json.dumps(verify_holdout(root), indent=2))


if __name__ == "__main__":
    main()
