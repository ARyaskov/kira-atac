#!/usr/bin/env python3
"""Estimate conditional beta-binomial correlation from independent null windows."""

import argparse
from collections import defaultdict
import csv
import json
from math import isfinite
from pathlib import Path

import numpy as np
from scipy.stats import betabinom


HEADER = ["contig", "start", "end", "trials", "central_count", "exposure_fraction"]


def counts(path):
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
        # Evaluate every eligible factorial order independently in log space.
        # Reuse results for equal observations and allocate at most 4096 terms.
        unique, inverse = np.unique(x, return_inverse=True)
        bounds = []
        for observed in unique:
            i = np.arange(min(observed, 4096), dtype=float)
            factors = (n - i) / (observed - i) * (
                (p * (1 - rho) + i * rho) / (1 - rho + i * rho))
            bounds.append(np.exp(np.log(factors).cumsum().min(initial=0)))
        return nominal, np.maximum(nominal, np.asarray(bounds)[inverse])
    scale = (1 - rho) / rho
    masses = np.exp(betabinom.logpmf(np.arange(n + 1), n, p * scale, (1 - p) * scale))
    tail = np.cumsum(masses[::-1])[::-1][x]
    return nominal, np.maximum(nominal, tail)


def validate(training, holdout):
    train_contigs, train = counts(training)
    test_contigs, test = counts(holdout)
    if train_contigs & test_contigs:
        raise ValueError("training and holdout must use disjoint contigs")
    raw, rho = estimate(train)
    thresholds = (0.05, 0.01, 0.001)
    observed = {str(q): {"nominal_hits": 0, "adjusted_hits": 0} for q in thresholds}
    for (n, p), x in test.items():
        nominal, adjusted = scores(n, x, p, rho)
        for q in thresholds:
            observed[str(q)]["nominal_hits"] += int(np.count_nonzero(nominal <= q))
            observed[str(q)]["adjusted_hits"] += int(np.count_nonzero(adjusted <= q))
    return {"raw_moment_estimate": raw, "rho": rho,
            "train_windows": sum(map(len, train.values())),
            "holdout_windows": sum(map(len, test.values())), "holdout": observed}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training", type=Path)
    parser.add_argument("holdout", type=Path)
    args = parser.parse_args()
    print(json.dumps(validate(args.training, args.holdout), indent=2))


if __name__ == "__main__":
    main()
