#!/usr/bin/env python3
"""Compare named TSS scores and locus specificity through full ArchR Arrow creation."""

import argparse
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from check_signac_metrics import integer_matrix


R_REFERENCE = r"""
suppressPackageStartupMessages(library(ArchR))
suppressPackageStartupMessages(library(GenomicRanges))
setwd(commandArgs(trailingOnly = TRUE)[1])
options(digits = 17)
addArchRThreads(threads = 1)
addArchRLocking(locking = FALSE)
sizes <- GRanges("chr1", IRanges(1L, 50000L), seqinfo = Seqinfo("chr1", 50000L))
bed <- read.delim("genes.bed", header = FALSE)
genes <- GRanges(bed$V1, IRanges(bed$V2 + 1L, bed$V3), strand = bed$V6,
                 seqinfo = seqinfo(sizes))
genes$symbol <- genes$gene_id <- bed$V4
tss <- resize(genes, width = 1, fix = "start")
gene_annotation <- list(genes = genes, exons = genes, TSS = tss)
genome_annotation <- list(genome = "nullGenome", chromSizes = sizes,
                          blacklist = sizes[FALSE])
arrows <- createArrowFiles(
    inputFiles = "fragments.tsv.gz", sampleNames = "fixture",
    validBarcodes = list(fixture = c("A-1", "B-1", "C-1")),
    geneAnnotation = gene_annotation, genomeAnnotation = genome_annotation,
    minTSS = 0, minFrags = 1L, minFragSize = 1L, excludeChr = NULL,
    addTileMat = FALSE, addGeneScoreMat = TRUE, nChunk = 1L,
    GeneScoreMatParams = list(extendUpstream = c(0L, 400L),
                             extendDownstream = c(0L, 400L), geneUpstream = 0L,
                             geneDownstream = 0L),
    threads = 1L, subThreading = FALSE, verbose = FALSE)
stopifnot(length(arrows) == 1L, file.exists(arrows))
project <- ArchRProject(ArrowFiles = arrows, outputDirectory = "project",
    copyArrows = FALSE, geneAnnotation = gene_annotation,
    genomeAnnotation = genome_annotation, showLogo = FALSE, threads = 1L)
table <- getCellColData(project, select = "TSSEnrichment")
write.table(data.frame(barcode = sub("^fixture#", "", rownames(table)),
                       tss_enrichment = table$TSSEnrichment),
    "archr_tss.tsv", quote = FALSE, row.names = FALSE, sep = "\t")
scores <- getMatrixFromProject(project, useMatrix = "GeneScoreMatrix")
activity <- as.matrix(SummarizedExperiment::assay(scores))
rownames(activity) <- SummarizedExperiment::rowData(scores)$name
colnames(activity) <- sub("^fixture#", "", colnames(activity))
write.table(activity, "archr_scores.tsv", quote = FALSE, sep = "\t")
writeLines(c(as.character(packageVersion("ArchR")), as.character(getRversion())),
           "versions.tsv")
"""


def stage(root):
    fragments = [
        (3990, 4011, "A-1"), (3993, 4021, "A-1"), (4020, 4034, "A-1"),
        (29960, 29980, "B-1"), (29963, 29983, "B-1"),
        (3995, 4015, "C-1"), (29968, 29988, "C-1"),
    ]
    # B has 40 flank cuts, more than the ArchR minimum density.
    fragments.extend((5911 + i, 5951 + i, "B-1") for i in range(20))
    source = root / "fragments.tsv"
    source.write_text("".join(
        f"chr1\t{start}\t{end}\t{barcode}\t1\n"
        for start, end, barcode in sorted(fragments)
    ))
    compressed = root / "fragments.tsv.gz"
    with compressed.open("wb") as stream:
        subprocess.run(["bgzip", "-c", source], stdout=stream, check=True)
    subprocess.run(["tabix", "-p", "bed", compressed], check=True)
    (root / "sizes").write_text("chr1\t50000\n")
    # The reference's gene-size scaling divides by the span of inverse widths.
    # Unequal gene widths keep that denominator nonzero.
    (root / "genes.bed").write_text(
        "chr1\t4000\t5200\tGENE_A\t0\t+\nchr1\t29000\t30000\tGENE_B\t0\t-\n"
    )
    (root / "tss.bed").write_text(
        "chr1\t4000\t4001\tGENE_A\t0\t+\nchr1\t29999\t30000\tGENE_B\t0\t-\n"
    )


def read_tss(path):
    with path.open() as stream:
        return {row["barcode"]: float(row["tss_enrichment"])
                for row in csv.DictReader(stream, delimiter="\t")}


def verify(binary, root):
    stage(root)

    def cli(*args):
        subprocess.run([binary, *args], cwd=root, check=True)

    cli("import-fragments", "--input", "fragments.tsv", "--output", "cache",
        "--sample", "fixture", "--library", "fixture", "--reference", "fixture",
        "--coordinates", "tn5-adjusted", "--deduplication", "collapsed")
    cli("qc", "--input", "cache", "--sizes", "sizes", "--tss", "tss.bed",
        "--qc-profile", "archr-tss", "--out", "qc")
    cli("gene-activity", "--input", "cache", "--sizes", "sizes", "--genes", "genes.bed",
        "--region", "gene-body", "--out", "activity")
    script = root / "archr_reference.R"
    script.write_text(R_REFERENCE)
    process = subprocess.run(["Rscript", "--vanilla", script, root], text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if process.returncode != 0:
        raise RuntimeError(process.stdout)
    expected_tss = read_tss(root / "archr_tss.tsv")
    actual_tss = read_tss(root / "qc/cells.tsv")
    if actual_tss != expected_tss or set(expected_tss) != {"A-1", "B-1", "C-1"}:
        raise ValueError(f"TSS discrepancy: KIRA={actual_tss}, ArchR={expected_tss}")
    counts = integer_matrix(root / "activity")
    with (root / "archr_scores.tsv").open() as stream:
        rows = csv.reader(stream, delimiter="\t")
        cells = next(rows)
        scores = {gene: dict(zip(cells, map(float, values), strict=True))
                  for gene, *values in rows}
    if scores.keys() != counts.keys() or any(scores[gene].keys() != counts[gene].keys()
                                             for gene in counts):
        raise ValueError(f"Different named activity axes: {scores}, {counts}")
    # KIRA body counts are zero outside each gene. In ArchR, the B-1
    # flank at 5911+ falls in a 500-base tile overlapping extended GENE_A.
    # Both methods still rank the intended gene first for A-1 and B-1.
    expected_body = {"GENE_A": {"A-1": 3, "B-1": 0, "C-1": 1},
                     "GENE_B": {"A-1": 0, "B-1": 2, "C-1": 1}}
    if counts != expected_body or not (
        scores["GENE_A"]["A-1"] > 0 and scores["GENE_B"]["A-1"] == 0
        and scores["GENE_B"]["B-1"] > scores["GENE_A"]["B-1"] > 0
        and all(scores[gene]["C-1"] > 0 for gene in counts)
    ):
        raise ValueError(f"Unexpected locus and tile signal: {counts}, {scores}")
    archr, r = (root / "versions.tsv").read_text().splitlines()
    return {"ArchR": archr, "R": r, "TSS": actual_tss, "counts": counts, "scores": scores}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="kira-archr-workflow-") as directory:
        print(json.dumps(verify(args.binary.resolve(strict=True), Path(directory)), indent=2))


if __name__ == "__main__":
    main()
