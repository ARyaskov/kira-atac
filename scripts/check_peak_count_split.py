#!/usr/bin/env python3
"""Compare public barcode decisions with ATAC labels and frozen RNA proxies."""
import argparse
import csv
import json
import math
from pathlib import Path
import random
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


def rna_counts(matrix):
    """Count expressed genes and UMIs on the RNA axis only, including uncalled barcodes."""
    import h5py
    with h5py.File(matrix) as handle:
        group = handle["matrix"]
        genes = group["features/feature_type"][:] == b"Gene Expression"
        ptr = group["indptr"][:]
        if not genes.any():
            raise ValueError("Missing Gene Expression features")
        result = {}
        for start in range(0, len(ptr) - 1, 4096):
            end = min(start + 4096, len(ptr) - 1)
            sl = slice(ptr[start], ptr[end])
            values = group["data"][sl]
            mask = genes[group["indices"][sl]] & (values > 0)
            offsets = ptr[start:end + 1] - ptr[start]
            # Cumulative sums also handle repeated pointers for empty columns.
            n = np.diff(np.r_[0, np.cumsum(mask, dtype=np.int64)][offsets])
            total = np.diff(np.r_[0, np.cumsum(values * mask, dtype=np.int64)][offsets])
            for b, umi, detected in zip(group["barcodes"][start:end], total, n, strict=True):
                result[b.decode()] = int(umi), int(detected)
    return result


def load(path, matrix):
    rna = rna_counts(matrix) if matrix else None
    rows = {}
    with path.open() as handle:
        reader = csv.DictReader(handle)
        arc = "gex_umis_count" in reader.fieldnames
        for row in reader:
            name = row["barcode"]
            if name == "NO_BARCODE":
                continue
            if arc:
                if rna is None:
                    raise ValueError("Multiome evaluation requires the raw feature matrix")
                label = None
                if name in rna:
                    umi, genes = rna[name]
                    label = 1 if umi >= 1000 and genes >= 500 else 0 if umi <= 10 else None
                depth, hits = row["atac_fragments"], row["atac_peak_region_fragments"]
            else:
                label = int(row["is__cell_barcode"])
                depth, hits = row["passed_filters"], row["peak_region_fragments"]
            if name in rows or not 0 <= int(hits) <= int(depth):
                raise ValueError(f"Invalid counts for {name}")
            rows[name] = int(depth), int(hits), label
    if rna is not None and rna.keys() - rows.keys():
        raise ValueError("Multiome metrics lack raw matrix barcodes")
    if not any(label == 1 for _, _, label in rows.values()):
        raise ValueError("No positive labels")
    return rows


def threshold(hits):
    # Independently minimize within-class squared error on individual rows.
    x = np.sort(np.log10([k for k in hits if k >= 10]))
    i = np.flatnonzero(np.diff(x)) + 1
    i = i[(i >= 20) & (i <= len(x) - 20)]
    j = len(x) - i
    left, right = x.cumsum()[i - 1], x[::-1].cumsum()[j - 1]
    sse = x @ x - left**2 / i - right**2 / j
    best = sse.argmin()
    low, high = left[best] / i[best], right[best] / j[best]
    assert high - low >= 1 - 1e-10
    return max(100, math.ceil(10 ** ((low + high) / 2) * (1 - 1e-10)))


def score(qc, rows, controls, split):
    positive = {b for b, (_, _, label) in rows.items() if label == 1}
    negative = {b for b, (d, _, label) in rows.items() if d and label == 0} - controls
    called = set()
    seen = set()
    with (qc / "barcode_decisions.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = row["barcode"]
            assert name in rows and name not in seen
            seen.add(name)
            if row["called_cell"] == "true":
                called.add(name)
            if split:
                assert row["call_p_value"] == row["call_q_value"] == "NA"
                assert (name in called) == (rows[name][1] >= split)
    assert seen == {b for b, (d, _, _) in rows.items() if d}
    if split:
        info = json.loads((qc / "cell_selection.json").read_text())
        assert info["peak_count_split"]["minimum"] == split
    tp, fp = len(positive & called), len(negative & called)
    return dict(all_negative_calls=len((negative | controls) & called),
                all_negatives=len(negative | controls), minimum=split, called=len(called), tp=tp, fp=fp, positives=len(positive),
                negatives=len(negative), without_atac=len(positive - seen),
                sensitivity=tp / len(positive), fpr=fp / len(negative),
                precision=tp / (tp + fp) if tp + fp else None,
                unlabelled_calls=len(called - controls - positive - negative))


def check(binary, path, root, raw, matrix):
    rows = load(path, matrix)
    if raw:
        # Fragment barcodes need not coincide with a producer's filtered counts.
        labels = {b: label for b, (_, _, label) in rows.items()}
        rows = {b: (0, 0, label) for b, label in labels.items()}
        with (raw / "cells.tsv").open() as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                b = r["barcode"]
                rows[b] = int(r["fragments"]), int(r["fragments_in_peaks"]), labels.get(b)
    negatives = sorted(b for b, (d, _, label) in rows.items() if d and label == 0)
    controls = set(random.Random(83261).sample(negatives, len(negatives) // 2))
    minimum = threshold(k for _, k, _ in rows.values())
    if raw:
        return {"raw": score(raw, rows, controls, minimum)}
    counts = root / "counts.tsv"
    with counts.open("w") as out:
        out.write("barcode\tfragments\tfragments_in_peaks\n")
        for b, (d, k, _) in rows.items():
            if d:
                out.write(f"{b}\t{d}\t{k}\n")
    background = root / "background"
    background.write_text("".join(b + "\n" for b in sorted(controls)))
    result = {}
    for mode, args in [("empirical", ["--background-barcodes", background]),
                       ("split", ["--peak-count-split"])]:
        dest = root / mode
        subprocess.run([binary, "call-cells", "--barcode-counts", "--input", counts,
                        "--out", dest, *args], check=True)
        result[mode] = score(dest / "qc", rows, controls, minimum if mode == "split" else None)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("metrics", type=Path)
    parser.add_argument("--raw-qc", type=Path, help="Score a prior fragment call instead")
    parser.add_argument("--raw-matrix", type=Path, help="Raw Multiome feature-barcode HDF5")
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        print(json.dumps(check(args.binary, args.metrics, Path(work), args.raw_qc, args.raw_matrix), indent=2))
