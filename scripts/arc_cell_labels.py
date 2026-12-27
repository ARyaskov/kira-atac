#!/usr/bin/env python3
"""Join raw ARC expression to ATAC fragment counts without using producer cell flags."""
import argparse
import csv
import gzip
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csc_matrix


MARKERS = ("CD3D", "NKG7", "MS4A1", "LYZ", "PPBP", "HBB", "CLEC4C")


def rna_labels(path):
    with h5py.File(path) as f:
        m = f["matrix"]
        genes = m["features/feature_type"][:] == b"Gene Expression"
        names = m["features/name"][:][genes]
        if not len(names):
            raise ValueError("No raw gene-expression axis")
        marker_indices = {name: np.flatnonzero(names == name.encode()) for name in MARKERS}
        ptr = m["indptr"][:].astype(np.int64)
        if (len(ptr) != len(m["barcodes"]) + 1 or ptr[0] or np.any(np.diff(ptr) < 0)
                or ptr[-1] != len(m["indices"]) or ptr[-1] != len(m["data"])):
            raise ValueError("Invalid CSC pointers")
        labels = {}
        for lo in range(0, len(ptr) - 1, 4096):
            hi = min(lo + 4096, len(ptr) - 1)
            sl = slice(ptr[lo], ptr[hi])
            data = m["data"][sl]
            index = m["indices"][sl]
            if (data.dtype.kind not in "ui" or np.any(data < 0)
                    or np.any(index < 0) or np.any(index >= len(genes))):
                raise ValueError("Invalid sparse feature counts")
            matrix = csc_matrix((data.astype(np.int64), index, ptr[lo:hi+1]-ptr[lo]),
                                shape=(len(genes), hi-lo))
            matrix.sum_duplicates()
            matrix.eliminate_zeros()
            gex = matrix[genes, :]
            detected = np.diff(gex.indptr)
            umi = np.asarray(gex.sum(axis=0)).ravel()
            strata = [[] for _ in range(hi-lo)]
            for name, indexes in marker_indices.items():
                for i in np.flatnonzero(gex[indexes, :].getnnz(axis=0)):
                    strata[i].append(name)
            for i, name in enumerate(m["barcodes"][lo:hi].astype(str)):
                if name in labels:
                    raise ValueError("Duplicate RNA barcode")
                if umi[i] >= 1000 and detected[i] >= 500:
                    labels[name] = ("cell", ",".join(strata[i]) or "other")
                elif umi[i] <= 10:
                    labels[name] = ("background", "low-RNA")
                else:
                    labels[name] = ("unknown", "intermediate")
    return labels


def convert(metrics, matrix, library, output):
    labels = rna_labels(matrix)
    opener = gzip.open if metrics.suffix == ".gz" else open
    with opener(metrics, "rt") as handle, gzip.open(output, "xt", compresslevel=1) as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(("library", "barcode", "fragments", "fragments_in_peaks", "label", "strata"))
        seen = set()
        for row in csv.DictReader(handle):
            name = row["barcode"]
            if name == "NO_BARCODE":
                continue
            if name in seen:
                raise ValueError("Duplicate ATAC barcode")
            seen.add(name)
            d, k = int(row["atac_fragments"]), int(row["atac_peak_region_fragments"])
            if not 0 <= k <= d:
                raise ValueError("Inconsistent fragment counts")
            writer.writerow((library, name, d, k, *labels.pop(name, ("unknown", "missing"))))
        if labels:
            raise ValueError("ATAC metrics missing RNA barcodes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("metrics", type=Path)
    parser.add_argument("raw_matrix", type=Path)
    parser.add_argument("library")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    convert(args.metrics, args.raw_matrix, args.library, args.output)
