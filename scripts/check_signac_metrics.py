#!/usr/bin/env python3
"""Compare KIRA fragment metrics with installed Signac on named edge cases."""

import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


R_REFERENCE = r"""
suppressPackageStartupMessages(library(Signac))
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(GenomicRanges))
setwd(commandArgs(trailingOnly = TRUE)[1])
options(digits = 17)
bed <- read.delim("genes.bed", header = FALSE)
genes <- GRanges(bed$V1, IRanges(bed$V2 + 1L, bed$V3), strand = bed$V6)
genes$gene_id <- genes$gene_name <- genes$transcript_id <- bed$V4
genes$gene_biotype <- "protein_coding"
genes$type <- "transcript"
tss <- resize(genes, width = 1, fix = "start")
ids <- c("C-1", "A-1", "B-1")
frag <- CreateFragmentObject("fragments.tsv.gz", cells = setNames(ids, ids), verbose = FALSE)
peak_counts <- Matrix::Matrix(matrix(1, 2, 3,
    dimnames = list(c("chr1-4000-5000", "chr1-8000-9000"), ids)), sparse = TRUE)
assay <- CreateChromatinAssay(counts = peak_counts, annotation = genes, fragments = frag)
atac <- CreateSeuratObject(assay, assay = "ATAC")
cohort <- subset(atac, cells = c("B-1", "A-1"))
suppressWarnings(cohort <- TSSEnrichment(cohort, tss.positions = tss, verbose = FALSE))
write.table(data.frame(barcode = colnames(cohort), tss_enrichment = cohort$TSS.enrichment),
    "cohort_tss.tsv", quote = FALSE, row.names = FALSE, sep = "\t")
suppressWarnings(atac <- TSSEnrichment(atac, tss.positions = tss, verbose = FALSE))
activity <- GeneActivity(atac, extend.upstream = 300, verbose = FALSE)
write.table(data.frame(barcode = colnames(atac), tss_enrichment = atac$TSS.enrichment),
    "signac_tss.tsv", quote = FALSE, row.names = FALSE, sep = "\t")
write.table(as.matrix(activity), "signac_activity.tsv", quote = FALSE, sep = "\t")
cat(as.character(packageVersion("Signac")), as.character(getRversion()), sep = "\n")
"""


def stage(root):
    # A and C have nonzero coverage in flanks. B has center and promoter
    # fragments but no flank insertions. Use cuts away from all boundaries.
    fragments = [
        (3047, 3088, "A-1"), (3750, 3911, "A-1"), (4050, 4150, "A-1"),
        (4070, 4177, "A-1"), (3980, 4090, "B-1"), (8120, 8200, "B-1"),
        (8948, 8990, "C-1"), (9950, 9988, "C-1"), (8900, 9015, "C-1"),
        (9100, 9200, "C-1"), (9920, 9960, "C-1"),
    ]
    source = root / "fragments.tsv"
    source.write_text("".join(f"chr1\t{a}\t{b}\t{c}\t1\n" for a, b, c in sorted(fragments)))
    compressed = root / "fragments.tsv.gz"
    with compressed.open("wb") as stream:
        subprocess.run(["bgzip", "-c", source], stdout=stream, check=True)
    subprocess.run(["tabix", "-p", "bed", compressed], check=True)
    (root / "cohort.tsv").write_text("A-1\nB-1\n")
    (root / "sizes").write_text("chr1\t15000\n")
    genes = ["chr1\t4000\t5000\tGENE_A\t0\t+\n", "chr1\t8000\t9000\tGENE_B\t0\t-\n"]
    (root / "genes.bed").write_text("".join(genes))
    (root / "tss.bed").write_text(
        "chr1\t4000\t4001\tGENE_A\t0\t+\nchr1\t8999\t9000\tGENE_B\t0\t-\n"
    )


def integer_matrix(root):
    rows = [line.split("\t")[3] for line in (root / "gene_regions.bed").read_text().splitlines()]
    cells = (root / "barcodes.tsv").read_text().splitlines()
    result = {gene: dict.fromkeys(cells, 0) for gene in rows}
    lines = [line for line in (root / "activity.mtx").read_text().splitlines()
             if not line.startswith("%")]
    assert tuple(map(int, lines[0].split())) == (len(rows), len(cells), len(lines) - 1)
    for line in lines[1:]:
        row, column, value = (int(field) for field in line.split())
        result[rows[row - 1]][cells[column - 1]] = value
    return result


def verify(binary, root):
    stage(root)

    def cli(*args):
        subprocess.run([binary, *args], cwd=root, check=True)

    cli("import-fragments", "--input", "fragments.tsv", "--output", "cache",
        "--sample", "sample", "--library", "library", "--reference", "fixture",
        "--coordinates", "tn5-adjusted", "--deduplication", "collapsed")
    cli("qc", "--input", "cache", "--sizes", "sizes", "--tss", "tss.bed",
        "--qc-profile", "signac-fast", "--out", "qc")
    cli("qc", "--input", "cache", "--sizes", "sizes", "--tss", "tss.bed",
        "--qc-profile", "signac-fast", "--tss-cohort", "cohort.tsv", "--out", "cohort")
    cli("gene-activity", "--input", "cache", "--sizes", "sizes", "--genes", "genes.bed",
        "--upstream", "300", "--out", "activity")
    script = root / "signac.R"
    script.write_text(R_REFERENCE)
    tag = subprocess.check_output(["Rscript", "--vanilla", script, root], text=True).splitlines()
    with (root / "qc/cells.tsv").open() as stream:
        kira = {row["barcode"]: row for row in csv.DictReader(stream, delimiter="\t")}
    with (root / "signac_tss.tsv").open() as stream:
        oracle = {row["barcode"]: float(row["tss_enrichment"])
                  for row in csv.DictReader(stream, delimiter="\t")}
    if kira.keys() != oracle.keys() or kira["B-1"]["tss_flank_imputed"] != "true":
        raise AssertionError((kira, oracle))
    errors = {barcode: abs(float(kira[barcode]["tss_enrichment"]) - expected)
              for barcode, expected in oracle.items()}
    if not all(math.isfinite(delta) and delta < 1e-12 for delta in errors.values()):
        raise AssertionError((kira, oracle))
    with (root / "cohort/cells.tsv").open() as stream:
        cohort = {row["barcode"]: row for row in csv.DictReader(stream, delimiter="\t")}
    with (root / "cohort_tss.tsv").open() as stream:
        oracle_cohort = {row["barcode"]: float(row["tss_enrichment"])
                         for row in csv.DictReader(stream, delimiter="\t")}
    if oracle_cohort.keys() != {"A-1", "B-1"} or kira["B-1"] == cohort["B-1"]:
        raise AssertionError((kira, cohort, oracle_cohort))
    for barcode, expected in oracle_cohort.items():
        if not math.isclose(float(cohort[barcode]["tss_enrichment"]), expected, abs_tol=1e-12):
            raise AssertionError((barcode, cohort[barcode], expected))
    with (root / "signac_activity.tsv").open() as stream:
        rows = csv.reader(stream, delimiter="\t")
        cells = next(rows)
        activity = {gene: dict(zip(cells, map(int, counts), strict=True))
                    for gene, *counts in rows}
    actual = integer_matrix(root / "activity")
    if actual != activity or sum(sum(row.values()) for row in actual.values()) == 0:
        raise AssertionError((actual, activity))
    return {"Signac": tag[0], "R": tag[1], "TSS_max_delta": max(errors.values()),
            "TSS_imputed": "B-1", "gene_activity": activity}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("binary", type=Path)
    args = cli.parse_args()
    with TemporaryDirectory(prefix="kira-signac-") as directory:
        print(json.dumps(verify(args.binary.resolve(strict=True), Path(directory)), indent=2))


if __name__ == "__main__":
    main()
