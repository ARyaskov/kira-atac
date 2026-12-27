#!/usr/bin/env python3
"""Check fixed-dispersion ATAC fits and compare estimated inference with edgeR and DESeq2."""

import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from check_differential import write_inputs
from check_differential_calibration import SCENARIOS, aggregate, generate


R_REFERENCE = r"""
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
setwd(args[1])
options(digits = 17)
counts <- as.matrix(read.delim("reference_counts.tsv", row.names = 1, check.names = FALSE))
stopifnot(all(counts >= 0), all(counts == round(counts)))
storage.mode(counts) <- "integer"
samples <- read.delim("samples.tsv", row.names = "sample_id")
groups <- read.delim("pseudobulk/groups.tsv", row.names = "group_id")
samples <- samples[groups[colnames(counts), "sample_id"], , drop = FALSE]
stopifnot(identical(rownames(samples), groups[colnames(counts), "sample_id"]))
rownames(samples) <- colnames(counts)
samples$condition <- relevel(factor(samples$condition), ref = "control")
samples$donor_id <- factor(samples$donor_id)
samples$batch <- factor(samples$batch)
nuisance <- if (args[2] == "paired") "donor_id" else "batch"
full <- reformulate(c(nuisance, "condition"))
reduced <- reformulate(nuisance)
design <- model.matrix(full, samples)
centered <- samples$exposure / exp(mean(log(samples$exposure)))
stopifnot(qr(design)$rank == ncol(design), all(centered > 0))
offset <- matrix(log(centered), nrow(counts), ncol(counts), byrow = TRUE)
dge <- DGEList(counts)
dge$offset <- offset
de <- DESeqDataSetFromMatrix(counts, samples, design = full)
sizeFactors(de) <- centered
emit <- function(name, edge, deseq) {
    output <- data.frame(feature_id = rownames(counts),
        edge_log2 = edge$table$logFC, edge_stat = edge$table[[3]],
        edge_p = edge$table$PValue, de_log2 = deseq$log2FoldChange,
        de_stat = deseq$stat, de_p = deseq$pvalue)
    stopifnot(identical(rownames(edge$table), rownames(counts)),
              identical(rownames(deseq), rownames(counts)))
    write.table(output, name, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
if (args[3] == "fixed") {
    dispersions(de) <- rep(0.1, nrow(de))
    de <- nbinomLRT(de, reduced = reduced)
    fixed <- glmFit(dge, design, dispersion = 0.1, prior.count = 0)
    emit("reference_fixed.tsv", glmLRT(fixed, coef = ncol(design)),
         results(de, independentFiltering = FALSE, cooksCutoff = FALSE))
} else {
    dge <- estimateDisp(dge, design)
    edge <- glmQLFTest(glmQLFit(dge, design), coef = ncol(design))
    de <- DESeq(de, test = "LRT", reduced = reduced, quiet = TRUE,
                minReplicatesForReplace = Inf)
    emit("reference_estimated.tsv", edge,
         results(de, independentFiltering = FALSE, cooksCutoff = FALSE))
}
cat(as.character(packageVersion("edgeR")), as.character(packageVersion("DESeq2")),
    as.character(getRversion()), sep = "\n")
"""


def read_table(text):
    rows = list(csv.DictReader(text.splitlines(), delimiter="\t"))
    keyed = {row["feature_id"]: row for row in rows}
    if len(rows) != len(keyed):
        raise ValueError("duplicate result feature ID")
    return keyed


def number(value):
    return None if value == "NA" else float(value)


def compare_fixed(kira, oracle):
    if kira.keys() != oracle.keys():
        raise ValueError("fixed-dispersion feature sets disagree")
    result = {}
    for name, tolerance in (("edge", 1e-4), ("de", 2e-4)):
        maxima = {}
        for kiri, external in (("log2_rate_ratio", "log2"),
                               ("likelihood_ratio", "stat"), ("p_value", "p")):
            deltas = [
                abs(float(kira[key][kiri]) - float(oracle[key][f"{name}_{external}"]))
                for key in kira
            ]
            if not all(math.isfinite(delta) and delta <= tolerance for delta in deltas):
                raise ValueError(f"{name} fixed-dispersion discrepancy for {kiri}: {max(deltas)}")
            maxima[kiri] = max(deltas)
        result[name] = maxima
    return result


def metrics(p_values, signal, family):
    tested = {key: p for key, p in p_values.items() if p is not None}
    ranked = sorted(tested, key=tested.__getitem__)
    bound = 1.0
    discovered = set()
    for rank, key in reversed(list(enumerate(ranked, 1))):
        p = tested[key]
        if not 0 <= p <= 1:
            raise ValueError("invalid p-value")
        bound = min(bound, p * len(family) / rank)
        if bound <= 0.05:
            discovered.add(key)
    false = len(discovered - signal)
    true = len(discovered & signal)
    return {
        "tested": len(ranked),
        "unavailable": len(family) - len(ranked),
        "null_tests": len(family - signal),
        "nominal_false": sum(p <= 0.05 for key, p in tested.items() if key not in signal),
        "false_discoveries": false,
        "true_discoveries": true,
        "true_hypotheses": len(signal),
        "false_discovery_proportion": false / max(1, false + true),
    }


def run(binary, root, r_script, scenario, seed, alternative, fixed):
    observations, counts, exposure, signal_ix = generate(scenario, seed, alternative)
    pseudobulk, samples = write_inputs(root, observations, counts, exposure)
    names = [f"peak{i}" for i in range(len(signal_ix))]
    mask = [sum(value > 0 for value in row) >= 4 for row in zip(*counts, strict=True)]
    features = {name for name, retain in zip(names, mask, strict=True) if retain}
    signal = {name for name, active in zip(names, signal_ix, strict=True) if active}
    design = ["--paired"] if scenario.paired else ["--batch-column", "batch"]
    command = [
        binary, "differential", "--allow-legacy", "--input", pseudobulk,
        "--metadata", samples, "--contrast", "condition,treated,control", "--method",
        "negative-binomial", "--exposure-column", "exposure", "--min-nonzero-samples",
        "4", "--out", "-", *design,
    ]
    if fixed:
        command.extend(["--dispersion", "0.1", "--nb-test", "lrt"])
    output = subprocess.run(command, check=True, capture_output=True, text=True)
    kira = read_table(output.stdout)
    if kira.keys() != features:
        raise ValueError("KIRA output disagrees with the label-independent count filter")
    with (root / "reference_counts.tsv").open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["id", *(f"group{i}" for i in range(len(counts)))])
        for name, row in zip(names, zip(*counts, strict=True), strict=True):
            if name in features:
                writer.writerow([name, *row])
    mode = "fixed" if fixed else "estimated"
    versions = subprocess.check_output(
        ["Rscript", "--vanilla", r_script, root, "paired" if scenario.paired else "batch", mode],
        text=True,
    ).strip().splitlines()
    oracle = read_table((root / f"reference_{mode}.tsv").read_text())
    if oracle.keys() != features:
        raise ValueError("reference changed tested feature IDs")
    if fixed:
        return versions, compare_fixed(kira, oracle)
    return versions, {
        "kira_ql": metrics({k: number(v["p_value"]) for k, v in kira.items()}, signal, features),
        "edgeR_ql": metrics({k: number(v["edge_p"]) for k, v in oracle.items()}, signal, features),
        "DESeq2_lrt": metrics({k: number(v["de_p"]) for k, v in oracle.items()}, signal, features),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--replicates", type=int, default=2)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    with TemporaryDirectory(prefix="kira-nb-oracles-") as directory:
        root = Path(directory)
        r_script = root / "references.R"
        r_script.write_text(R_REFERENCE)
        binary = args.binary.resolve(strict=True)
        versions, fixed = run(binary, root / "fixed", r_script, SCENARIOS[0], 1357, True, True)
        output = {}
        for i, scenario in enumerate(SCENARIOS):
            for alternative in (False, True):
                tag = scenario.name + ("-mixed" if alternative else "-null")
                results = [
                    run(binary, root / tag / str(rep), r_script,
                        scenario, 1357 + 10000 * i + rep, alternative, False)[1]
                    for rep in range(args.replicates)
                ]
                output[tag] = {
                    method: aggregate([result[method] for result in results])
                    for method in results[0]
                }
        print(json.dumps({
            "versions": dict(zip(("edgeR", "DESeq2", "R"), versions, strict=True)),
            "fixed_nb2_lrt_max_absolute_deltas": fixed,
            "replicates": args.replicates,
            "estimated_scenarios": output,
        }, indent=2))


if __name__ == "__main__":
    main()
