#!/usr/bin/env python3
"""Estimate conditional beta-binomial correlation from independent null windows."""

import argparse
from collections import defaultdict
import csv
import json
from math import isfinite, log, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import betabinom


HEADER = ["contig", "start", "end", "trials", "central_count", "exposure_fraction"]


def counts(path, width=None):
    panels = defaultdict(list)
    ends = {}
    with path.open() as file:
        reader = csv.reader(file, delimiter="\t")
        if next(reader, None) != HEADER:
            raise ValueError(f"{path}: expected tab-delimited schema {HEADER}")
        for chrom, start, end, trials, central, probability in reader:
            begin, stop, n, x = map(int, (start, end, trials, central))
            p = float(probability)
            if (not chrom or begin < ends.get(chrom, 0) or stop <= begin
                    or (width is not None and stop - begin != width)
                    or not 0 <= x <= n <= 2**53 - 1 or not 0 < p < 1):
                raise ValueError(f"{path}: invalid or overlapping window {chrom}:{begin}-{stop}")
            ends[chrom] = stop
            panels[n, p].append(x)
    if not panels:
        raise ValueError(f"{path}: empty null panel")
    return set(ends), panels


def estimate(panels):
    numerator = denominator = 0.0
    for (n, p), x in panels.items():
        variance = n * p * (1 - p)
        numerator += float(np.sum((np.asarray(x) - n * p) ** 2 - variance))
        denominator += len(x) * variance * (n - 1)
    if denominator <= 0:
        raise ValueError("training panel needs at least one window with two endpoints")
    raw = numerator / denominator
    if not isfinite(raw) or raw >= 1:
        raise ValueError("training panel is inconsistent with the supplied exposure means")
    return raw, max(raw, 0.0)


def scores(n, x, p, rho):
    x = np.asarray(x)
    phat = np.maximum(x / max(n, 1), p)
    with np.errstate(divide="ignore", invalid="ignore"):
        kl = phat * np.log(phat / p) + np.where(
            phat == 1, 0.0, (1 - phat) * np.log((1 - phat) / (1 - p)))
    nominal = np.exp(-n * kl)
    if rho == 0 or n == 0 or np.all(nominal == 1):
        return nominal, nominal
    if n > 65_536:
        return nominal, np.maximum(nominal, factorial_upper(n, x, p, rho))
    scale = (1 - rho) / rho
    masses = np.exp(betabinom.logpmf(np.arange(n + 1), n, p * scale, (1 - p) * scale))
    tail = np.cumsum(masses[::-1])[::-1][x]
    return nominal, np.maximum(nominal, tail)


def factorial_upper(n, x, p, rho):
    """Evaluate bounded-order factorial moments in independent log space."""
    unique, inverse = np.unique(x, return_inverse=True)
    bounds = []
    for observed in unique:
        if observed == 0:
            bounds.append(1.0)
            continue
        i = np.arange(min(observed, 4096), dtype=float)
        rates = np.full_like(i, p)
        rates[1:] = (p * (1 - rho) + i[1:] * rho) / (1 - rho + i[1:] * rho)
        factors = (n - i) / (observed - i) * rates
        bounds.append(np.exp(np.log(factors).cumsum().min(initial=0)))
    return np.maximum(np.finfo(float).tiny, np.asarray(bounds)[inverse])


def correlation_upper(panels, error, hypotheses):
    """Empirical Bernstein bound conditional on totals and exposure."""
    observed = expected = squares = 0.0
    windows = 0
    for (n, p), x in panels.items():
        if n < 2:
            continue
        normalizer = n * (n - 1)
        values = np.asarray(x, dtype=float)
        discordance = 2.0 * values * (n - values) / normalizer
        observed += float(np.sum(discordance))
        squares += float(discordance @ discordance)
        expected += 2.0 * len(x) * p * (1 - p)
        windows += len(x)
    if not expected:
        raise ValueError("training panel needs windows with at least two endpoints")
    if windows == 1:
        return 1.0
    # Apply the one-sided bound to 1 - discordance. The sample variance
    # is the same for both forms, and the windows can have different means.
    variance = max(0.0, (squares - observed * (observed / windows)) / (windows - 1))
    log_error = log(2.0 * hypotheses) - log(error)
    margin = sqrt(2.0 * variance * windows * log_error)
    margin += 7.0 * windows * log_error / (3.0 * (windows - 1))
    return max(0.0, min(1.0, 1.0 - (observed - margin) / expected))


def evaluate(test, rho, upper=None):
    thresholds = (0.05, 0.01, 0.001)
    observed = {str(q): {"nominal_hits": 0, "adjusted_hits": 0} for q in thresholds}
    for (n, p), x in test.items():
        nominal, adjusted = scores(n, x, p, rho)
        conservative = np.maximum(nominal, factorial_upper(n, x, p, upper)) if upper else nominal
        for q in thresholds:
            observed[str(q)]["nominal_hits"] += int(np.count_nonzero(nominal <= q))
            observed[str(q)]["adjusted_hits"] += int(np.count_nonzero(adjusted <= q))
            if upper is not None:
                row = observed[str(q)]
                row["bounded_hits"] = row.get("bounded_hits", 0) + int(
                    np.count_nonzero(conservative <= q))
    return observed


def validate(training, holdout):
    train_contigs, train = counts(training)
    test_contigs, test = counts(holdout)
    if train_contigs & test_contigs:
        raise ValueError("training and holdout must use disjoint contigs")
    raw, rho = estimate(train)
    return {"raw_moment_estimate": raw, "rho": rho,
            "train_windows": sum(map(len, train.values())),
            "holdout_windows": sum(map(len, test.values())), "holdout": evaluate(test, rho)}


def calibrate_strata(specs, delta, bin_size, out):
    groups = defaultdict(set)
    records = {}
    for library, radius_label, endpoint, training, holdout in specs:
        radius = int(radius_label)
        key = library, radius, endpoint
        if (not library or radius < 1 or endpoint not in ("left", "right")
                or key in records):
            raise ValueError(f"invalid or duplicate stratum {key}")
        groups[library].add((radius, endpoint))
        width = bin_size + 2 * radius
        train_contigs, train = counts(Path(training), width)
        test_contigs, test = counts(Path(holdout), width)
        if train_contigs & test_contigs:
            raise ValueError(f"training and holdout must use disjoint contigs in {key}")
        raw, rho = estimate(train)
        upper = correlation_upper(train, delta, len(specs))
        records[key] = (raw, rho, upper, sum(map(len, train.values())), test)
    radii = sorted({radius for _, radius, _ in records})
    expected = {(radius, endpoint) for radius in radii for endpoint in ("left", "right")}
    if any(layout != expected for layout in groups.values()):
        raise ValueError("every library requires both endpoints at each radius")
    bounds = {key: max(value[2] for (_, radius, end), value in records.items()
                       if key == (radius, end)) for key in expected}
    report = []
    for (library, radius, endpoint), (raw, rho, upper, train_windows, test) in sorted(records.items()):
        common = bounds[radius, endpoint]
        report.append({
            "library": library, "radius": radius, "endpoint": endpoint,
            "raw_moment_estimate": raw, "rho": rho, "rho_upper": upper,
            "shared_rho_upper": common, "train_windows": train_windows,
            "holdout_windows": sum(map(len, test.values())),
            "holdout_expected_center_cuts": sum(len(x) * n * p for (n, p), x in test.items()),
            "holdout_observed_center_cuts": sum(sum(x) for x in test.values()),
            "holdout": evaluate(test, rho, common),
        })
    with out.open("x") as handle:
        print("calibration_error", delta, sep="\t", file=handle)
        print("bin_size", bin_size, sep="\t", file=handle)
        print("radius", "left_rho_upper", "right_rho_upper", sep="\t", file=handle)
        for radius in radii:
            print(radius, bounds[radius, "left"], bounds[radius, "right"], sep="\t", file=handle)
    return {"calibration_error": delta, "bin_size": bin_size, "strata": report}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training", type=Path, nargs="?")
    parser.add_argument("holdout", type=Path, nargs="?")
    parser.add_argument("--stratum", nargs=5, action="append",
                        metavar=("LIBRARY", "RADIUS", "ENDPOINT", "TRAIN", "HOLDOUT"))
    parser.add_argument("--calibration-error", type=float)
    parser.add_argument("--bin-size", type=int, default=500)
    parser.add_argument("--out-bounds", type=Path)
    args = parser.parse_args()
    if args.stratum:
        if (args.training or args.holdout or args.out_bounds is None
                or args.calibration_error is None or not 0 < args.calibration_error < 1
                or args.bin_size <= 0):
            parser.error("stratified calibration requires a positive error, bin size and new bounds path")
        result = calibrate_strata(args.stratum, args.calibration_error, args.bin_size, args.out_bounds)
    else:
        if not args.training or not args.holdout or args.out_bounds or args.calibration_error is not None:
            parser.error("supply training and holdout panels or declare simultaneous calibration strata")
        result = validate(args.training, args.holdout)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
