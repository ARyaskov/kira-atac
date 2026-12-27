#!/usr/bin/env python3
"""Stress the fixed calling policy with thinning and matched-depth null barcodes."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from check_peak_count_split import load


def evaluate(binary, directory, rows, fraction, seed):
    rng = np.random.default_rng(seed)
    data = np.array(list(rows.values()), dtype=np.int64)
    depth, hits, labels = data.T
    positive = labels == 1
    # Simulate one ambient-only barcode per labelled cell with exactly its
    # original depth. The assumed hit probability is fixed across depths.
    ambient_depth = depth[positive]
    ambient_hits = rng.binomial(ambient_depth, 0.02)
    depth = np.r_[depth, ambient_depth]
    hits = np.r_[hits, ambient_hits]
    labels = np.r_[labels, np.full(len(ambient_depth), 2)]
    missed = rng.binomial(depth - hits, fraction)
    hits = rng.binomial(hits, fraction)
    depth = missed + hits
    counts = directory / "input"
    with counts.open("w") as out:
        out.write("barcode\tfragments\tfragments_in_peaks\n")
        for i in np.flatnonzero(depth):
            out.write(f"b{i}\t{depth[i]}\t{hits[i]}\n")
    dest = directory / "result"
    run = subprocess.run([binary, "call-cells", "--input", counts, "--barcode-counts",
                          "--peak-count-split", "--min-frip", "0.1", "--out", dest],
                         capture_output=True, text=True)
    if run.returncode:
        if "no supported peak-count split" in run.stderr and not dest.exists():
            return dict(fraction=fraction, supported=False)
        raise RuntimeError(run.stderr)
    qc = dest / "qc"
    cutoff = json.loads((qc / "cell_selection.json").read_text())["peak_count_split"]["minimum"]
    called = hits >= cutoff
    retained = called & (10 * hits >= depth)
    seen = np.zeros(len(depth), dtype=bool)
    with (qc / "barcode_decisions.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            i = int(row["barcode"][1:])
            assert not seen[i]
            seen[i] = True
            assert called[i] == (row["called_cell"] == "true")
            assert retained[i] == (row["retained"] == "true")
    assert np.array_equal(seen, depth > 0)
    result = dict(fraction=fraction, supported=True, cutoff=cutoff)
    for index, name in enumerate(("producer_negative", "producer_positive", "ambient")):
        group = labels == index
        result[name] = dict(total=int(group.sum()), called=int(called[group].sum()),
                            retained=int(retained[group].sum()))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("singlecell_csv", type=Path)
    args = parser.parse_args()
    rows = load(args.singlecell_csv, None)
    reports = []
    for fraction in (1, 0.5, 0.25, 0.1, 0.05, 0.01):
        with TemporaryDirectory() as scratch:
            reports.append(evaluate(args.binary, Path(scratch), rows, fraction, 67123))
    print(json.dumps(reports, indent=2))
