#!/usr/bin/env python3
"""Validate the paired donor-influence guard on fresh two-sided simulations."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binomtest

from check_differential_calibration import aggregate
from check_moderated_power import MIN_NONZERO, PAIR_COUNTS, SCENARIOS, panel, report
from check_nb_references import number, read_table
from check_power_paired_nb import adjusted_p


def profiled_effect(counts, exposure, dispersion):
    """Solve the scalar treatment score after profiling the donor intercepts."""
    control, treated = np.asarray(counts, dtype=float)
    if control.sum() == 0 or treated.sum() == 0:
        return None
    depth_ratio = exposure[1] / exposure[0]
    total = control + treated

    def score(beta):
        ratio = depth_ratio * math.exp(beta)
        linear = 1 + ratio - dispersion * (control * ratio + treated)
        quadratic = 2 * dispersion * ratio
        root = np.hypot(linear, 2 * np.sqrt(quadratic * total))
        control_mean = np.empty_like(control)
        positive = linear >= 0
        control_mean[positive] = (
            2 * total[positive] / (root[positive] + linear[positive])
        )
        control_mean[~positive] = (
            (root[~positive] - linear[~positive]) / (2 * quadratic[~positive])
        )
        treated_mean = control_mean * ratio
        return ((treated - treated_mean) / (1 + dispersion * treated_mean)).sum()

    return brentq(score, -40.0, 40.0, xtol=1e-11) / math.log(2)


def guarded_by_reference(key, row, counts, exposure):
    active = counts.sum(axis=0) > 0
    counts, exposure = counts[:, active], exposure[:, active]
    dispersion = float(row["dispersion"])
    effect = profiled_effect(counts, exposure, dispersion)
    if effect is None or not math.isclose(
            effect, float(row["log2_rate_ratio"]), rel_tol=2e-6, abs_tol=4e-6):
        raise ValueError(f"Independent paired profile disagrees with the full fit for {key}")
    for omitted in range(counts.shape[1]):
        keep = np.arange(counts.shape[1]) != omitted
        leave_one_out = profiled_effect(counts[:, keep], exposure[:, keep], dispersion)
        if leave_one_out is None or leave_one_out * effect <= 0:
            return True
        if abs(leave_one_out) <= abs(effect) / 2:
            return True
    return False


def verify_candidate(before, after, family, pairs, samples, verify_profile):
    if before.keys() != family.keys() or after.keys() != family.keys():
        raise ValueError("Donor guard changed the feature family")
    new_p = {key: number(row["p_value"]) for key, row in after.items()}
    expected_q = adjusted_p(new_p, family)
    exposure = np.loadtxt(samples, skiprows=1, delimiter="\t", usecols=5).reshape(2, pairs)
    flags = 0
    profile_tests = 0
    for key, guarded in after.items():
        plain = before[key]
        if guarded["nb_test"] != "moderated-ql-guarded":
            raise ValueError(f"Missing saved donor guard status for {key}")
        for field in ("dispersion", "log2_rate_ratio", "likelihood_ratio", "test_statistic",
                      "quasi_dispersion", "denominator_df"):
            if guarded[field] != plain[field]:
                raise ValueError(f"Donor guard changed original {field} for {key}")
        if plain["p_value"] == "NA":
            if any(guarded[field] != plain[field] for field in ("fit_status", "p_value", "q_value")):
                raise ValueError(f"Donor guard changed an unavailable test for {key}")
            continue
        flag = guarded["fit_status"] == "donor-sensitive"
        flags += int(flag)
        if verify_profile:
            counts = np.array(family[key]).reshape(2, pairs)
            expected = guarded_by_reference(key, plain, counts, exposure)
            if flag != expected:
                raise ValueError(f"Donor guard disagrees with independent profiles for {key}")
            profile_tests += 1
        if flag:
            if new_p[key] != 1 or number(guarded["q_value"]) != 1:
                raise ValueError(f"Donor-sensitive peak not assigned p = q = 1 for {key}")
        elif guarded["fit_status"] != plain["fit_status"] or guarded["p_value"] != plain["p_value"]:
            raise ValueError(f"Donor guard changed an unflagged feature for {key}")
        if not math.isclose(float(guarded["q_value"]), expected_q[key],
                            rel_tol=1e-12, abs_tol=1e-13):
            raise ValueError(f"Guarded BH disagrees for {key}")
    return flags, profile_tests


def run(binary, root, pairs, scenario, replicate):
    # Keep the new panel disjoint from all moderated-power calibration seeds.
    bundle, samples, family, signs, spiked, digest = panel(root, pairs, scenario, 26100 + replicate)
    command = [binary, "differential", "--allow-legacy", "--input", bundle, "--metadata", samples,
               "--contrast", "condition,treated,control", "--method", "negative-binomial",
               "--paired", "--exposure-column", "exposure", "--min-nonzero-samples", str(MIN_NONZERO),
               "--nb-test", "moderated-ql", "--nb-alternative", "two-sided", "--out", "-"]
    outcomes = [read_table(subprocess.run([*command, *extra], check=True, text=True,
                                          capture_output=True).stdout)
                for extra in ((), ("--nb-donor-guard",))]
    flags, profile_tests = verify_candidate(
        *outcomes, family, pairs, samples, scenario == "outlier-mixed" and (replicate == 0 or
            (pairs, replicate) in {(4, 2), (16, 1), (16, 2), (16, 6)})
        or (pairs, scenario, replicate) == (16, "outlier-null", 2)
    )
    output = {}
    for method, rows in zip(("moderated_ql", "donor_guard"), outcomes, strict=True):
        output[method] = report(
            {key: number(row["p_value"]) for key, row in rows.items()},
            {key: number(row["log2_rate_ratio"]) for key, row in rows.items()},
            family, signs, spiked,
        )
    return output, flags, profile_tests, digest


def null_frequency(cohorts):
    """Estimate the chance of at least one false discovery per independent cohort."""
    events = sum(row["false_discoveries"] > 0 for row in cohorts)
    interval = binomtest(events, len(cohorts)).proportion_ci(method="exact")
    return dict(events=events, cohorts=len(cohorts), rate=events / len(cohorts),
                interval_95=[interval.low, interval.high])


def benchmark(binary, root, replicates, workers, null_validation=False):
    scenarios = ("null", "outlier-null") if null_validation else SCENARIOS
    start = 10000 if null_validation else 0
    cases = [(pairs, scenario, replicate + start) for pairs in PAIR_COUNTS
             for scenario in scenarios for replicate in range(replicates)]

    def evaluate(case):
        pairs, scenario, replicate = case
        name = f"{pairs}-pairs-{scenario}"
        with TemporaryDirectory(dir=root, prefix=f"{name}-{replicate:02}-") as folder:
            return name, run(binary, Path(folder), pairs, scenario, replicate)

    panels = defaultdict(lambda: defaultdict(list))
    counts = defaultdict(lambda: defaultdict(int))
    digests = defaultdict(list)
    with ThreadPoolExecutor(max_workers=workers) as executor:
        for name, (methods, flags, profile_tests, digest) in executor.map(evaluate, cases):
            for method, result in methods.items():
                panels[name][method].append(result)
            counts[name]["flagged"] += flags
            counts[name]["independent_profile_checks"] += profile_tests
            digests[name].append(digest)
    return {
        "replicates_per_scenario": replicates,
        "first_replicate": 26100 + start,
        "global_null": {
            name: {method: null_frequency(cohorts) for method, cohorts in methods.items()}
            for name, methods in panels.items() if name.endswith("-null")
        },
        "panels": {
            name: {
                method: {**aggregate(cohorts), "cohorts_with_false_calls":
                         sum(cohort["false_discoveries"] > 0 for cohort in cohorts)}
                for method, cohorts in methods.items()
            }
            for name, methods in panels.items()
        },
        "guard_checks": counts,
        "inputs_sha256": digests,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=lambda s: Path(s).resolve(strict=True))
    parser.add_argument("--replicates", type=int, default=8)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--null-validation", action="store_true",
                        help="Use a separate global-null panel starting at replicate 36100")
    args = parser.parse_args()
    if min(args.replicates, args.workers) < 1:
        parser.error("replicates and workers must be positive")
    with TemporaryDirectory(prefix="kira-atac-donor-guard-") as folder:
        print(json.dumps(benchmark(args.binary, Path(folder), args.replicates, args.workers,
                                   args.null_validation),
                         indent=2))


if __name__ == "__main__":
    main()
