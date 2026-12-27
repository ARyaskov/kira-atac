#!/usr/bin/env python3
"""Execute the released ArchR TSS formula on an independent interval fixture."""

import argparse
from pathlib import Path
import subprocess


REFERENCE = r"""
suppressPackageStartupMessages(library(GenomicRanges))
release <- parse(commandArgs(trailingOnly = TRUE)[1])
definitions <- Filter(function(code) {
  is.call(code) && identical(code[[1]], as.name("<-")) &&
  identical(code[[2]], as.name(".fastTSSEnrichment"))
}, as.list(release))
stopifnot(length(definitions) == 1L)
env <- new.env()
eval(definitions[[1]], env)
# Use independent in-memory fixtures for the HDF5 calls. The released
# function still constructs ranges, applies the floor and rounds scores.
env$.validArrow <- identity
env$.validGRanges <- identity
env$.logDiffTime <- function(...) NULL
env$.fastTSSCounts <- function(feature, ArrowFile, cellNames, ...) {
    # These are the fixture's endpoint bases expressed in closed
    # 1-based coordinates. Test membership with findOverlaps.
    traces <- list(A = c(4000L, 4002L),
                   B = c(4001L, 4002L, rep(seq(5962, 6000, 2) + 1L, each = 2L)))
    hits <- lapply(traces, function(positions) {
        count <- table(feature$type[subjectHits(findOverlaps(
            GRanges("c", IRanges(positions, width = 1)), feature))])
        c(nWindow = if ("window" %in% names(count)) count[["window"]] else 0,
          nFlank = if ("flank" %in% names(count)) count[["flank"]] else 0)
    })
    data.frame(do.call(rbind, hits)[cellNames, , drop = FALSE])
}
tss <- GRanges("c", IRanges(c(4001L, 4001L), width = 1),
               strand = c("+", "-"), seqinfo = Seqinfo("c", seqlengths = 10000L))
result <- env$.fastTSSEnrichment(tss, "fixture", cellNames = c("A", "B"))
print(result$tssScores)
stopifnot(identical(unname(result$tssScores), c(0.198, 0.099)))
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release_source", type=Path,
                        help="Trusted CreateArrow.R from the ArchR v1.0.3 release")
    args = parser.parse_args()
    subprocess.run(
        ["Rscript", "--vanilla", "-e", REFERENCE, args.release_source.resolve(strict=True)],
        check=True,
    )


if __name__ == "__main__":
    main()
