#!/usr/bin/env python3
"""Benchmark two-sided paired NB tests with shared families and explicit offsets."""

import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import f

from check_differential import write_inputs
from check_differential_calibration import aggregate
from check_nb_references import metrics, number, read_table
from check_power_paired_nb import adjusted_p


PAIR_COUNTS = (4, 8, 16)
SCENARIOS = ("null", "mixed", "outlier-null", "outlier-mixed")
PEAKS = 192
MIN_NONZERO = 4
PANEL_SCHEMA = 1

R_BENCHMARK = r"""
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
options(digits = 17)
for (folder in readLines(args[[1]])) {
    counts <- as.matrix(read.delim(file.path(folder, "count-table.tsv"), row.names = 1,
                                   check.names = FALSE))
    storage.mode(counts) <- "integer"
    metadata <- read.delim(file.path(folder, "samples.tsv"), row.names = "sample_id")
    metadata <- metadata[colnames(counts), , drop = FALSE]
    stopifnot(identical(rownames(metadata), colnames(counts)), all(metadata$exposure > 0))
    metadata$condition <- relevel(factor(metadata$condition), ref = "control")
    metadata$donor_id <- factor(metadata$donor_id)
    full <- ~donor_id + condition
    reduced <- ~donor_id
    design <- model.matrix(full, metadata)
    stopifnot(qr(design)$rank == ncol(design))
    exposure <- metadata$exposure / exp(mean(log(metadata$exposure)))
    dge <- DGEList(counts)
    dge$offset <- matrix(rep(log(exposure), each = nrow(counts)), nrow = nrow(counts))
    dge <- estimateDisp(dge, design, robust = TRUE)
    edge <- glmQLFTest(glmQLFit(dge, design, robust = TRUE), coef = ncol(design))$table
    de <- DESeqDataSetFromMatrix(counts, metadata, design = full)
    sizeFactors(de) <- exposure
    de <- DESeq(de, test = "LRT", reduced = reduced, quiet = TRUE,
                minReplicatesForReplace = Inf)
    deseq <- results(de, independentFiltering = FALSE, cooksCutoff = FALSE)
    stopifnot(identical(rownames(edge), rownames(counts)),
              identical(rownames(deseq), rownames(counts)))
    output <- data.frame(feature_id = rownames(counts), edge = edge$PValue,
                         edge_log2 = edge$logFC, deseq = deseq$pvalue,
                         deseq_log2 = deseq$log2FoldChange)
    write.table(output, file.path(folder, "reference.tsv"), sep = "\t",
                row.names = FALSE, quote = FALSE, na = "NA")
}
cat(paste(as.character(getRversion()), as.character(packageVersion("edgeR")),
          as.character(packageVersion("DESeq2")), sep = "\t"))
"""


def panel(root, pairs, scenario, replicate, *, sparse_effects=False):
    rng = np.random.default_rng([890647, pairs, SCENARIOS.index(scenario), replicate])
    treated = np.repeat([0, 1], pairs)
    donor = np.tile(np.arange(pairs), 2)
    exposure = rng.lognormal(np.log(1000), 0.33, 2 * pairs) * (1 + 0.7 * treated)
    rates = np.geomspace(0.0008, 0.034, PEAKS)
    dispersion = (0.07 + 0.21 * (rates / rates.max()) ** 0.35) * rng.lognormal(0, 0.28, PEAKS)
    dispersion[7::19] *= 5
    donor_factor = rng.lognormal(0, 0.45, size=(pairs, PEAKS))
    effects = np.zeros(PEAKS)
    if scenario.endswith("mixed"):
        stride = 32 if sparse_effects else 4
        effects[::stride] = -1.25
        effects[stride // 2::stride] = 1.25
    means = (exposure[:, None] * rates * donor_factor[donor] *
             np.exp2(treated[:, None] * effects))
    counts = rng.poisson(rng.gamma(1 / dispersion, means * dispersion))
    spiked = set()
    if scenario.startswith("outlier"):
        null = np.flatnonzero(effects == 0)
        for peak in rng.choice(null, size=PEAKS // 12, replace=False):
            sample = rng.integers(2 * pairs)
            counts[sample, peak] = 12 * (counts[sample, peak] + 1)
            spiked.add(f"peak{peak}")
    design = list(zip(treated, donor, np.zeros(2 * pairs, int), np.zeros(2 * pairs), strict=True))
    bundle, samples = write_inputs(root, design, counts.tolist(), exposure.tolist())
    family = {f"peak{i}": counts[:, i].tolist()
              for i in range(PEAKS) if np.count_nonzero(counts[:, i]) >= MIN_NONZERO}
    sign = {f"peak{i}": int(np.sign(effect)) for i, effect in enumerate(effects) if effect}
    with (root / "count-table.tsv").open("w", encoding="ascii", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["feature_id", *(f"sample{i}" for i in range(2 * pairs))])
        for feature, row in family.items():
            writer.writerow([feature, *row])
    signature = hashlib.sha256(samples.read_bytes() + (root / "count-table.tsv").read_bytes()
                               + repr((sign, sorted(spiked))).encode()).hexdigest()
    return bundle, samples, family, sign, spiked, signature


def report(probabilities, log2, family, signs, spiked):
    result = metrics(probabilities, set(signs), set(family))
    q = adjusted_p(probabilities, family)
    calls = {key for key, value in q.items() if value <= 0.05}
    result["decreasing_discoveries"] = sum(signs.get(key) == -1 for key in calls)
    result["increasing_discoveries"] = sum(signs.get(key) == 1 for key in calls)
    result["wrong_sign_discoveries"] = sum(
        key in signs and (log2[key] is None or log2[key] * signs[key] <= 0) for key in calls
    )
    result["outlier_false_discoveries"] = len(calls & spiked)
    result["outlier_hypotheses"] = len(spiked)
    return result


def run_kira(binary, inputs, pairs, moderated=False):
    bundle, samples, family, signs, spiked, _ = inputs
    command = [binary, "differential", "--allow-legacy", "--input", bundle, "--metadata",
               samples, "--contrast", "condition,treated,control", "--method", "negative-binomial",
               "--paired", "--exposure-column", "exposure", "--min-nonzero-samples",
               str(MIN_NONZERO), "--nb-alternative", "two-sided", "--out", "-"]
    if moderated:
        command.extend(["--nb-test", "moderated-ql"])
    output = subprocess.run(command, check=True, text=True, capture_output=True)
    rows = read_table(output.stdout)
    if rows.keys() != family.keys():
        raise ValueError("The command changed the predefined feature family")
    probabilities = {key: number(row["p_value"]) for key, row in rows.items()}
    expected_q = adjusted_p(probabilities, family)
    for key, row in rows.items():
        p = probabilities[key]
        q = number(row["q_value"])
        if moderated and row["nb_test"] != "moderated-ql":
            raise ValueError(f"Expected the moderated test for {key}, saw {row['nb_test']}")
        if p is None:
            if q is not None or row["fit_status"] == "converged":
                raise ValueError(f"Inconsistent missing test for {key}")
            continue
        statistic, denominator = float(row["test_statistic"]), float(row["denominator_df"])
        active_pairs = sum(a > 0 or b > 0 for a, b in
                           zip(family[key][:pairs], family[key][pairs:], strict=True))
        if (row["fit_status"] != "converged" or not math.isfinite(statistic)
                or statistic < 0 or not math.isfinite(denominator)
                or denominator < active_pairs - 1):
            raise ValueError(f"Invalid F-test inputs for {key}")
        if not moderated and denominator != active_pairs - 1 + 10:
            raise ValueError(f"Unexpected legacy residual degrees of freedom for {key}")
        ratio, scale = float(row["likelihood_ratio"]), float(row["quasi_dispersion"])
        if scale < 1 or not math.isclose(statistic, ratio / scale, abs_tol=1e-13, rel_tol=1e-12):
            raise ValueError(f"Likelihood ratio and quasi-dispersion disagree for {key}")
        if not math.isclose(p, f.sf(statistic, 1, denominator), abs_tol=1e-12, rel_tol=2e-8):
            raise ValueError(f"F tail disagrees with SciPy for {key}")
        if q is None or not math.isclose(q, expected_q[key], abs_tol=1e-13, rel_tol=1e-12):
            raise ValueError(f"BH adjustment disagrees for {key}")
    log2 = {key: number(row["log2_rate_ratio"]) for key, row in rows.items()}
    return report(probabilities, log2, family, signs, spiked)


def read_r(folder, inputs):
    _, _, family, signs, spiked, _ = inputs
    rows = read_table((folder / "reference.tsv").read_text())
    if rows.keys() != family.keys():
        raise ValueError("R changed the predefined feature family")
    return {
        label: report({key: number(row[p]) for key, row in rows.items()},
                      {key: number(row[lfc]) for key, row in rows.items()}, family, signs, spiked)
        for label, p, lfc in [("edgeR", "edge", "edge_log2"), ("DESeq2", "deseq", "deseq_log2")]
    }


def prepare_reference(root, cases, base, baseline_digest):
    case_list = root / "r-folders.txt"
    case_list.write_text("".join(f"{root / name}\n" for name, *_ in cases))
    r_script = root / "benchmark.R"
    r_script.write_text(R_BENCHMARK)
    with (root / "r-messages.txt").open("w") as messages:
        run = subprocess.run(["Rscript", "--vanilla", r_script, case_list], text=True,
                             stdout=subprocess.PIPE, stderr=messages)
    if run.returncode:
        raise RuntimeError((root / "r-messages.txt").read_text()[-6000:])
    r, edge, de = run.stdout.strip().split("\t")
    return {
        "schema": PANEL_SCHEMA,
        "baseline_sha256": baseline_digest,
        "versions": {"R": r, "edgeR": edge, "DESeq2": de},
        "cases": {
            name: {"input_sha256": inputs[-1], **read_r(root / name, inputs),
                   "previous_ql": run_kira(base, inputs, pairs)}
            for name, pairs, _, inputs in cases
        },
    }


def power_differences(panels):
    """Preserve pairing and donor-count strata in the Monte Carlo interval."""
    rng = np.random.default_rng(2906817)
    output = {}
    for label, suffix in (("clean", "-pairs-mixed"), ("contaminated", "-pairs-outlier-mixed")):
        draws = np.zeros(10000)
        observed = 0
        total = 0
        for name, methods in panels.items():
            if not name.endswith(suffix) or "moderated_ql" not in methods:
                continue
            before, after = methods["previous_ql"], methods["moderated_ql"]
            differences = np.array([b["true_discoveries"] - a["true_discoveries"]
                                    for a, b in zip(before, after, strict=True)])
            samples = rng.integers(len(before), size=(len(draws), len(before)))
            draws += differences[samples].sum(axis=1)
            observed += int(differences.sum())
            total += sum(row["true_hypotheses"] for row in before)
        if total:
            output[label] = {"absolute_gain": observed / total,
                             "paired_cohort_bootstrap_95": (np.quantile(draws / total, [0.025, 0.975])
                                                            .tolist())}
    return output


def benchmark(root, args):
    cases = []
    for pairs in PAIR_COUNTS:
        for scenario in SCENARIOS:
            for replicate in range(args.replicates):
                name = f"{pairs}-pairs-{scenario}-{replicate:02}"
                cases.append((name, pairs, scenario, panel(root / name, pairs, scenario, replicate)))
    with args.baseline.open("rb") as stream:
        baseline_digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if args.reference_cache and args.reference_cache.is_file():
        cached = json.loads(args.reference_cache.read_text())
    else:
        cached = prepare_reference(root, cases, args.baseline, baseline_digest)
        if args.reference_cache:
            with args.reference_cache.open("x") as stream:
                json.dump(cached, stream, indent=2)
    if (cached["schema"] != PANEL_SCHEMA or cached["baseline_sha256"] != baseline_digest
            or set(cached["cases"]) != {name for name, *_ in cases}):
        raise ValueError("Reference cache does not match the requested panel or baseline")
    panels = defaultdict(lambda: defaultdict(list))
    for name, pairs, scenario, inputs in cases:
        case = cached["cases"][name]
        if case["input_sha256"] != inputs[-1]:
            raise ValueError(f"Reference inputs changed for {name}")
        methods = {method: receipt for method, receipt in case.items() if method != "input_sha256"}
        if args.binary:
            methods["moderated_ql"] = run_kira(args.binary, inputs, pairs, moderated=True)
        for method, result in methods.items():
            panels[f"{pairs}-pairs-{scenario}"][method].append(result)
    binary_digest = None
    if args.binary:
        with args.binary.open("rb") as stream:
            binary_digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return {
        "replicates_per_scenario": args.replicates,
        "versions": cached["versions"],
        "baseline_sha256": baseline_digest,
        "candidate_sha256": binary_digest,
        "power_differences": power_differences(panels),
        "panels": {
            name: {
                method: {**aggregate(cohorts), "cohorts_with_false_calls":
                         sum(cohort["false_discoveries"] > 0 for cohort in cohorts)}
                for method, cohorts in methods.items()
            }
            for name, methods in panels.items()
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", nargs="?", type=lambda s: Path(s).resolve(strict=True),
                        help="Executable with moderated-ql. Omit to run only the references.")
    parser.add_argument("--baseline", required=True, type=lambda s: Path(s).resolve(strict=True))
    parser.add_argument("--replicates", type=int, default=12)
    parser.add_argument("--reference-cache", type=Path)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("replicates must be positive")
    with TemporaryDirectory(prefix="kira-atac-moderated-power-") as folder:
        print(json.dumps(benchmark(Path(folder), args), indent=2))


if __name__ == "__main__":
    main()
