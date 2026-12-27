"""Exercise the public ARC import and export commands on paired SeuratData assays."""

import argparse
import gzip
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from scipy.io import mmread


EXTRACT = """
suppressPackageStartupMessages(library(Matrix))
source_dir <- commandArgs(trailingOnly=TRUE)[1]
read_assay <- function(modality) {
    env <- new.env()
    path <- file.path(source_dir, paste0("pbmc.", modality, ".rda"))
    keys <- load(path, envir=env)
    stopifnot(length(keys) == 1)
    assay <- attr(env[[keys[1]]], "assays")[[1]]
    mat <- attr(assay, "counts")[, seq_len(256), drop=FALSE]
    stopifnot(!is.null(rownames(mat)), !is.null(colnames(mat)))
    writeLines(rownames(mat), paste0(modality, ".labels"))
    mat
}
rna <- read_assay("rna")
atac <- read_assay("atac")
stopifnot(identical(colnames(rna), colnames(atac)))
writeLines(colnames(atac), "barcodes.tsv")
writeMM(rbind(rna, atac), "matrix.mtx")
"""


def verify(binary, data, root):
    subprocess.run(["Rscript", "--vanilla", "-e", EXTRACT, data], cwd=root, check=True)
    source = root / "source"
    source.mkdir()
    for name in ["matrix.mtx", "barcodes.tsv"]:
        with (root / name).open("rb") as src, gzip.open(source / (name + ".gz"), "wb") as dst:
            shutil.copyfileobj(src, dst)
    with gzip.open(source / "features.tsv.gz", "wt") as out:
        # The Seurat count matrix has gene names without ARC locus metadata.
        for gene in (root / "rna.labels").read_text().splitlines():
            print(gene, gene, "Gene Expression", "NA", "NA", "NA", sep="\t", file=out)
        for peak in (root / "atac.labels").read_text().splitlines():
            contig, start, end = peak.rsplit("-", 2)
            label = f"{contig}:{start}-{end}"
            print(label, label, "Peaks", contig, start, end, sep="\t", file=out)
    subprocess.run(
        [binary, "import-matrix", "--format", "multiome", "--input", source,
         "--sample", "PBMC", "--library", "Multiome", "--reference", "SeuratData",
         "--deduplication", "collapsed", "--barcode-state", "filtered", "--out", "paired"], cwd=root, check=True
    )
    subprocess.run(
        [binary, "export-matrix", "--format", "multiome", "--input", "paired",
         "--out", "restored"], cwd=root, check=True
    )
    for name in ["barcodes.tsv.gz", "features.tsv.gz"]:
        with gzip.open(source / name) as before, gzip.open(root / "restored" / name) as after:
            if before.read() != after.read():
                raise ValueError(f"ARC axis mismatch for {name}")
    before = mmread(root / "matrix.mtx").tocsc()
    after = mmread(root / "restored" / "matrix.mtx.gz").tocsc()
    if before.shape != after.shape or (before != after).nnz:
        raise ValueError("paired ARC counts differ")
    print(f"Matched paired axes and {before.nnz} counts in {before.shape}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("data", type=Path, help="pbmcMultiome.SeuratData/data directory")
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        verify(args.binary.resolve(), args.data.resolve(), Path(work))
