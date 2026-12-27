#!/usr/bin/env python3
"""Compare the local peak CLI with SciPy and quantify held-out calibration."""

import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.stats import betabinom

from calibrate_peak_background import HEADER, correlation_upper, factorial_upper, scores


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


def verify_deep(root, binary):
    # The exact tail is independently tractable for this deep regression case.
    with (root / "deep").open("w") as out:
        for i in range(90000):
            start = 250 if i < 30000 else 410
            out.write(f"chr1\t{start}\t{start+2}\tcell{i}\t1\n")
    command = [binary, "call-peaks", "--input", "deep", "--sizes", "sizes",
               "--adjusted-fragments", "--method", "local", "--peak-boundaries", "tested",
               "--bin-size", "100", "--background-radius", "200", "--max-q", "0.05",
               "--background-rho", "0.05", "--out", "deep.bed"]
    subprocess.run(command, cwd=root, check=True)
    row, = (root / "deep.bed").read_text().splitlines()
    assert row.split("\t")[:3] == ["chr1", "400", "500"]
    actual = float(row.split("\t")[5])
    exact = 2 * np.exp(betabinom.logpmf(np.arange(60000, 90001), 90000, 3.8, 15.2)).sum()
    assert exact <= actual < 0.002, (exact, actual)
    _, upper = scores(90000, [60000, 0, 60000], 0.2, 0.05)
    np.testing.assert_allclose(2 * upper[[0, 2]], actual, rtol=1e-9)
    assert upper[1] == 1
    return {"exact": float(exact), "bound": actual}


def panel(path, chrom, draws, n=100, p=0.2, width=2500):
    with path.open("w") as handle:
        print(*HEADER, sep="\t", file=handle)
        for i, x in enumerate(draws):
            print(chrom, i * width, (i + 1) * width, n, x, p, sep="\t", file=handle)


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


def draws(rng, n, p, rho, size):
    if rho == 0:
        return rng.binomial(n, p, size)
    concentration = (1 - rho) / rho
    return rng.binomial(n, rng.beta(p * concentration, (1 - p) * concentration, size))


def verify_bounds(root, binary):
    rng = np.random.default_rng(994775)
    error = 0.01
    args = ["--bin-size", "100", "--calibration-error", str(error)]
    truth = {}
    for library, offset in (("a", 0), ("b", 0.015)):
        for radius, baseline in ((200, 0.02), (300, 0.04)):
            for endpoint, shift in (("left", 0.0), ("right", 0.03)):
                rho = baseline + offset + shift
                name = f"{library}-{radius}-{endpoint}"
                width = 100 + 2 * radius
                probability = 100 / width
                train, holdout = f"{name}-train.tsv", f"{name}-holdout.tsv"
                panel(root / train, "chr1", draws(rng, 100, probability, rho, 20_000),
                      p=probability, width=width)
                panel(root / holdout, "chr2", draws(rng, 100, probability, rho, 5_000),
                      p=probability, width=width)
                args += ["--stratum", library, str(radius), endpoint, train, holdout]
                truth[library, radius, endpoint] = rho
    script = Path(__file__).with_name("calibrate_peak_background.py")
    command = [sys.executable, "-B", script, *args, "--out-bounds", "bounds.tsv"]
    report = json.loads(subprocess.check_output(command, cwd=root, text=True))
    assert report["calibration_error"] == error
    assert len(report["strata"]) == 8
    bounds = {}
    for result in report["strata"]:
        radius, endpoint = result["radius"], result["endpoint"]
        rho = truth[result["library"], radius, endpoint]
        assert rho <= result["rho_upper"] < 0.2
        assert result["holdout"]["0.01"]["bounded_hits"] <= 65
        bounds[radius, endpoint] = result["shared_rho_upper"]
    assert len(set(bounds.values())) == 4

    # Check the proposed envelope where the exact tail may fall as rho rises.
    for (radius, _), upper in bounds.items():
        p = 100 / (100 + 2 * radius)
        x = np.arange(1, 101)
        envelope = factorial_upper(100, x, p, upper)
        for rho in np.linspace(0.001, upper, 17):
            scale = (1 - rho) / rho
            masses = np.exp(betabinom.logpmf(np.arange(101), 100, p * scale, (1 - p) * scale))
            exact = np.cumsum(masses[::-1])[::-1][1:]
            assert np.all(exact <= envelope * (1 + 1e-10))

    file = root / "bounded-fragments"
    file.write_text("".join(f"chr1\t{start}\t{start + 2}\tbarcode{i}\t1\n"
                            for i, start in enumerate([250] * 5 + [410] * 55)))
    subprocess.run([binary, "call-peaks", "--method", "local", "--adjusted-fragments",
                    "--input", file.name, "--sizes", "sizes", "--out", "bounded.bed",
                    "--bin-size", "100", "--background-radius", "200,300",
                    "--background-rho-bounds", "bounds.tsv", "--max-q", "1",
                    "--peak-boundaries", "tested"], cwd=root, check=True)
    row = next(row for row in (root / "bounded.bed").read_text().splitlines()
               if row.startswith("chr1\t400\t500\t"))
    p_actual, q_actual = map(float, row.split("\t")[5:7])
    expected = {}
    for (radius, endpoint), upper in bounds.items():
        k, n, p = 55, 60, 100 / (100 + 2 * radius)
        phat = k / n
        nominal = np.exp(-n * (phat * np.log(phat / p)
                              + (1 - phat) * np.log((1 - phat) / (1 - p))))
        expected[radius, endpoint] = max(nominal, factorial_upper(n, [k], p, upper)[0])
    p_expected = min(1, 2 * min(max(expected[radius, end] for radius in (200, 300))
                                for end in ("left", "right")))
    # The other occupied bin is depleted in both endpoints and has p=1.
    q_expected = error + (1 - error) * min(1, p_expected * 10 * sum(1 / i for i in range(1, 11)))
    np.testing.assert_allclose([p_actual, q_actual], [p_expected, q_expected], rtol=1e-10)
    assert 0 < p_actual < q_actual < 1

    # Tighter concentration on more independent windows without changing the rate estimate.
    small = {(20, 0.2): [2, 4, 8, 5]}
    large = {(20, 0.2): small[20, 0.2] * 100}
    assert correlation_upper(large, error, 8) < correlation_upper(small, error, 8)
    alternative = draws(rng, 100, 0.6, 0.04, 5_000)
    nominal, point = scores(100, alternative, 0.2, 0.04)
    upper = bounds[200, "left"]
    bounded = np.maximum(nominal, factorial_upper(100, alternative, 0.2, upper))
    rates = [float(np.mean(values <= 0.01)) for values in (nominal, point, bounded)]
    assert 0.25 < rates[2] < rates[1] < rates[0]
    # Prove that metadata, endpoint and geometry checks cannot be silently bypassed.
    bad = subprocess.run([*command[:-2], "--stratum", "a", "200", "left",
                          "a-200-left-train.tsv", "a-200-left-holdout.tsv",
                          "--out-bounds", "bad.tsv"], cwd=root, capture_output=True, text=True)
    assert bad.returncode and "duplicate stratum" in bad.stderr and not (root / "bad.tsv").exists()
    return {"strata": report["strata"], "cli_p": p_actual, "cli_q": q_actual,
            "power_at_raw_p_0.01": dict(zip(("nominal", "fixed", "bounded"), rates))}


def verify_control_geometry(root):
    builder = Path(__file__).with_name("make_peak_control_windows.py")
    (root / "control.sizes").write_text("".join(f"chr{i}\t1000\n" for i in range(1, 23)))
    (root / "mask.bed").write_text("chr1\t500\t1000\n")
    (root / "labels.csv").write_text("barcode,is__cell_barcode\ncell,1\n")
    fragments = (("chr1", 90, 120, "background"), ("chr1", 140, 160, "background"),
                 ("chr1", 205, 220, "background"), ("chr1", 150, 170, "cell"),
                 ("chr1", 560, 580, "background"), ("chr2", 90, 120, "background"))
    compressed = gzip.compress("".join(f"{c}\t{s}\t{e}\t{b}\t1\n"
                                      for c, s, e, b in fragments).encode())
    command = [sys.executable, "-B", builder, "-", "mask.bed", "labels.csv",
               "control.sizes", "odd", "even", "--bin-size", "100",
               "--radius", "100", "--radius", "200", "--endpoint", "both"]
    subprocess.run(command, cwd=root, input=compressed, check=True)
    expected = {
        ("odd", 100, "left"): (3, 1), ("odd", 100, "right"): (3, 2),
        ("odd", 200, "left"): (3, 1), ("odd", 200, "right"): (3, 1),
        ("even", 100, "left"): (1, 0), ("even", 100, "right"): (1, 1),
        ("even", 200, "left"): (1, 0), ("even", 200, "right"): (1, 0),
    }
    for (partition, radius, endpoint), counts in expected.items():
        path = root / partition / f"{radius}-{endpoint}.tsv"
        _, row = path.read_text().splitlines()
        contig, start, end, trials, central, exposure = row.split("\t")
        assert contig == ("chr1" if partition == "odd" else "chr2")
        assert int(start) == 0 and int(end) == 100 + 2 * radius
        assert (int(trials), int(central)) == counts
        assert float(exposure) == 100 / int(end)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        verify_cli(root, args.binary.resolve())
        report = verify_holdout(root)
        report["deep"] = verify_deep(root, args.binary.resolve())
        verify_control_geometry(root)
        report["uncertainty"] = verify_bounds(root, args.binary.resolve())
        print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
