"""Validate cohort gating with independent simulated null references and targets."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import binomtest, f, false_discovery_control

from check_moderated_power import MIN_NONZERO, PAIR_COUNTS, SCENARIOS, panel
from check_nb_references import number, read_table


def run(args):
    result = subprocess.run(args, text=True, capture_output=True)
    if result.returncode:
        raise RuntimeError(result.stderr)
    return result.stdout


def scores(p):
    simes = np.min(np.sort(p) * len(p) / np.arange(1, len(p) + 1))
    return min(1., simes), np.log(np.maximum(np.finfo(float).tiny, p)).mean()


def probabilities(rows):
    return np.array([1.0 if row["p_value"] == "NA" else float(row["p_value"]) for row in rows])


def validate_target(table, references, truth):
    keys, rows = list(table), list(table.values())
    p = probabilities(rows)
    tested = np.array([r["fit_status"] in ("converged", "donor-sensitive") for r in rows])
    raw = np.ones(len(rows))
    raw[tested] = f.sf([float(r["test_statistic"]) for r in rows if r["test_statistic"] != "NA"],
                       1, [float(r["denominator_df"]) for r in rows if r["test_statistic"] != "NA"])
    guarded = raw.copy()
    guarded[[r["fit_status"] == "donor-sensitive" for r in rows]] = 1.0
    np.testing.assert_allclose(guarded, p, rtol=2e-8, atol=1e-12)
    q = false_discovery_control(p)
    stats = scores(p)
    gate = max(min(1., 2 * (1 + np.min((controls <= stats).sum(axis=0))) / (len(controls) + 1))
               for controls in references)
    for i, row in enumerate(rows):
        if row["nb_test"] != "moderated-ql-guarded-gated":
            raise ValueError("Missing calibration label")
        if abs(float(row["cohort_p_value"]) - gate) > 1e-13:
            raise ValueError("Cohort rank disagrees with independent calculation")
        for col, expected in (("q_value", max(q[i], gate)), ("bh_q_value", q[i])):
            value = number(row[col])
            if (tested[i] and (value is None or not math.isclose(
                    value, expected, abs_tol=1e-13, rel_tol=1e-12))) or (not tested[i] and value is not None):
                raise ValueError(f"Wrong {col} for {keys[i]}")
    signal = np.array([key in truth for key in keys])

    def measure(accepted):
        tp = int(np.count_nonzero(accepted & signal))
        fp = int(np.count_nonzero(accepted & ~signal))
        return [tp, fp, fp / max(1, tp + fp), tp / max(1, len(truth))]

    return [measure(false_discovery_control(raw) <= 0.05), measure(q <= 0.05),
            measure(np.maximum(q, gate) <= 0.05)]


def cohort(binary, pairs, scenario, index, controls=None, *, sparse_effects=False):
    with TemporaryDirectory() as scratch:
        inputs, samples, family, truth, _, digest = panel(
            Path(scratch), pairs, scenario, index, sparse_effects=sparse_effects)
        # The simulator assigns integer donor labels within each cohort.
        lines = samples.read_text().splitlines()
        for i in range(1, len(lines)):
            row = lines[i].split("\t")
            row[2] = f"{pairs}-{scenario}-{index}-{row[2]}"
            lines[i] = "\t".join(row)
        samples.write_text("\n".join(lines) + "\n")
        cmd = [binary, "differential", "--allow-legacy", "--input", inputs, "--metadata", samples,
               "--contrast", "condition,treated,control", "--method", "negative-binomial",
               "--paired", "--exposure-column", "exposure", "--min-nonzero-samples", str(MIN_NONZERO),
               "--nb-test", "moderated-ql", "--nb-donor-guard", "--out", "-"]
        if controls is None:
            receipt = run([*cmd, "--nb-null-summary"])
            summary = json.loads(receipt)
            if summary["tested"] != len(family) or truth:
                raise ValueError("Unexpected reference cohort")
            stats = float(summary["simes"]), float(summary["mean_log_p"])
            if index in (62000, 72000):
                baseline = read_table(run(cmd))
                if baseline.keys() != family.keys():
                    raise ValueError("Invalid null family")
                np.testing.assert_allclose(stats, scores(probabilities(baseline.values())),
                                           atol=1e-12, rtol=1e-12)
            return digest, receipt, stats
        for path in controls:
            cmd.extend(["--nb-null-reference", path])
        table = read_table(run(cmd))
        if table.keys() != family.keys():
            raise ValueError("Target family changed")
        return digest, validate_target(table, controls.values(), truth), len(table)


def summarize(data):
    values = np.array(data)
    result = {}
    for i, name in enumerate(("raw_ql", "guard", "gated")):
        tp, fp, fdp, power = values[:, i, :].T
        events = int(np.count_nonzero(fp))
        interval = binomtest(events, len(data)).proportion_ci(method="exact")
        result[name] = dict(tp=int(tp.sum()), fp=int(fp.sum()), mean_fdp=float(fdp.mean()),
                            power=float(power.mean()), cohorts_with_fp=events,
                            probability_any_fp_interval=list(interval))
    # Paired resampling of cohorts preserves the shared counts across methods.
    rng = np.random.default_rng(69019)
    draws = rng.integers(len(data), size=(10000, len(data)))
    for label, vector in [("power_change_from_raw", values[:, 2, 3] - values[:, 0, 3]),
                          ("power_change_from_guard", values[:, 2, 3] - values[:, 1, 3]),
                          ("gated_fdp", values[:, 2, 2])]:
        result[label] = np.quantile(vector[draws].mean(axis=1), [.025, .975]).tolist()
    return result


def check_fixed_panel(panels):
    # Regression bounds for known inputs, not acceptance criteria for new studies.
    for pairs in (4, 8, 16):
        for condition in ("", "outlier-"):
            prefix = f"{pairs}-{condition}"
            null = panels[prefix + "null"]
            if null["gated"]["cohorts_with_fp"] > 16:
                raise ValueError(f"More than 16 of 320 fixed null targets passed at {prefix}null")
            dense = panels[prefix + "mixed"]
            if dense["gated"]["tp"] != dense["guard"]["tp"]:
                raise ValueError(f"Lost guarded true discoveries at {prefix}mixed")
    for key, minimum in (("4-mixed", 780), ("8-mixed", 5000), ("8-mixed-sparse", 125)):
        if panels[key]["gated"]["tp"] < minimum:
            raise ValueError(f"Power regression on fixed targets at {key}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--training", type=int, default=300)
    parser.add_argument("--null", type=int, default=320)
    parser.add_argument("--mixed", type=int, default=128)
    signals = parser.add_mutually_exclusive_group()
    signals.add_argument("--both-densities", action="store_true",
                         help="Reuse controls for 96-effect and 12-effect mixed panels")
    signals.add_argument("--sparse-effects", action="store_true",
                        help="Test 12 true effects in 192 features with new mixed-cohort seeds")
    parser.add_argument("--small-panel", action="store_true",
                        help="Use fresh controls and replicates for 4 and 8 pairs")
    args = parser.parse_args()
    if (not 39 <= args.training <= 1000 or min(args.null, args.mixed, args.workers) < 1
            or args.mixed > 2000):
        parser.error("expected 39 to 1000 controls per stratum and 1 to 2000 mixed cohorts")
    pairs_to_test = (4, 8) if args.small_panel else PAIR_COUNTS
    seed_offset = 10000 if args.small_panel else 0
    output = {"seed_offset": seed_offset, "binary_sha256": hashlib.sha256(args.binary.read_bytes()).hexdigest(),
              "sparse_effects": args.sparse_effects, "both_densities": args.both_densities,
              "training_per_stratum": args.training, "panels": {}}
    identities = set()
    with TemporaryDirectory() as scratch, ThreadPoolExecutor(args.workers) as pool:
        for pairs in pairs_to_test:
            controls = {}
            for scenario in ("null", "outlier-null"):
                def fit(index):
                    return cohort(args.binary, pairs, scenario, index)

                first = 62000 + seed_offset
                refs = list(pool.map(fit, range(first, first + args.training)))
                path = Path(scratch) / f"{pairs}-{scenario}.jsonl"
                path.write_text("".join(row[1] for row in refs))
                controls[path] = np.asarray([row[2] for row in refs])
                identities.update(row[0] for row in refs)
            cases = [(s, args.sparse_effects and s.endswith("mixed")) for s in SCENARIOS]
            if args.both_densities:
                cases.extend((s, True) for s in SCENARIOS if s.endswith("mixed"))
            for scenario, sparse in cases:
                n = args.mixed if scenario.endswith("mixed") else args.null

                def test(index):
                    return cohort(args.binary, pairs, scenario, index, controls,
                                  sparse_effects=sparse)

                start = seed_offset + (66000 if sparse else 64000)
                trials = list(pool.map(test, range(start, start + n)))
                identities.update(x[0] for x in trials)
                label = f"{pairs}-{scenario}" + ("-sparse" if sparse else "")
                output["panels"][label] = dict(cohorts=n, hypotheses=sum(x[2] for x in trials),
                                               **summarize([x[1] for x in trials]))
    mixed_runs = args.mixed * (2 if args.both_densities else 1)
    expected = len(pairs_to_test) * 2 * (args.training + args.null + mixed_runs)
    if len(identities) != expected:
        raise ValueError("Repeated simulation input")
    output["distinct_cohorts"] = expected
    output["inputs_sha256"] = hashlib.sha256("".join(sorted(identities)).encode()).hexdigest()
    print(json.dumps(output, indent=2))
    if (args.both_densities and not args.small_panel
            and (args.training, args.null, args.mixed) == (300, 320, 128)):
        check_fixed_panel(output["panels"])


if __name__ == "__main__":
    main()
