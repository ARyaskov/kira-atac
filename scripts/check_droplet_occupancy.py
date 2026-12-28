#!/usr/bin/env python3
"""Check frozen cell calls against externally assigned droplet labels."""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from calibrate_cells import proportion, valid

COUNT_HEADER = ("library", "barcode", "fragments", "fragments_in_peaks")
LABEL_HEADER = ("library", "barcode", "occupancy", "cell_type")
DEPTH_BINS = ((0, 1), (1, 100), (100, 1000), (1000, 10000), (10000, None))


def read_table(path, header, library):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", strict=True)
        if tuple(next(rows, ())) != header:
            raise ValueError(f"Unexpected header in {path}")
        seen = set()
        for row in rows:
            if len(row) != len(header):
                raise ValueError(f"Invalid row width in {path} at line {rows.line_num}")
            observed_library, barcode, *fields = row
            if observed_library != library or not valid(barcode) or barcode in seen:
                raise ValueError(f"Invalid or repeated library/barcode in {path} at line {rows.line_num}")
            seen.add(barcode)
            yield barcode, fields


def read_counts(path, library):
    counts = {}
    for barcode, fields in read_table(path, COUNT_HEADER, library):
        if any(not field.isascii() or not field.isdecimal() for field in fields):
            raise ValueError(f"Invalid integer count for {barcode}")
        depth, hits = map(int, fields)
        if not 0 <= hits <= depth <= 2**64 - 1:
            raise ValueError(f"Invalid fragment counts for {barcode}")
        counts[barcode] = depth, hits
    return counts


def read_labels(path, library, evidence):
    positive = "occupied" if evidence == "observed-occupancy" else "tag-supported"
    labels = {}
    for barcode, (occupancy, cell_type) in read_table(path, LABEL_HEADER, library):
        if evidence == "protein-proxy" and occupancy == "empty":
            raise ValueError("Absence of protein support cannot establish an empty droplet")
        if occupancy not in (positive, "empty", "unknown") or not valid(cell_type):
            raise ValueError(f"Invalid occupancy label for {barcode}")
        if occupancy != positive and cell_type != "NA":
            raise ValueError(f"Only positive labels may carry a cell type ({barcode})")
        labels[barcode] = occupancy, cell_type
    return labels


def check_cli(binary, counts, library, model_path, model):
    expected = {
        barcode for barcode, (depth, hits) in counts.items()
        if depth and hits >= model["minimum_hits"]
        and 100 * hits >= model["minimum_frip_percent"] * depth
    }
    seen, called = set(), set()
    if not any(depth for depth, _ in counts.values()):
        raise ValueError("At least one barcode requires positive ATAC depth to check the CLI")
    with TemporaryDirectory(prefix="kira-atac-droplet-") as scratch:
        count_path = Path(scratch) / "counts.tsv"
        output = Path(scratch) / "calls"
        with count_path.open("w", encoding="utf-8", newline="") as handle:
            rows = csv.writer(handle, delimiter="\t", lineterminator="\n")
            rows.writerow(COUNT_HEADER[1:])
            rows.writerows((b, d, k) for b, (d, k) in counts.items() if d)
        subprocess.run([binary, "call-cells", "--barcode-counts", "--input", count_path,
                        "--cell-calibration", model_path, "--library", library, "--out", output],
                       check=True)
        qc = output / "qc"
        with (qc / "barcode_decisions.tsv").open(encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t", strict=True):
                barcode = row["barcode"]
                if barcode not in counts or not counts[barcode][0] or barcode in seen:
                    raise ValueError(f"Unexpected CLI barcode {barcode}")
                seen.add(barcode)
                required = str(barcode in expected).lower()
                if (row["called_cell"] != required or row["retained"] != required
                        or row["call_p_value"] != "NA" or row["call_q_value"] != "NA"):
                    raise ValueError(f"Unexpected CLI decision for {barcode}")
                if required == "true":
                    called.add(barcode)
        summary = json.loads((qc / "cell_selection.json").read_text(encoding="utf-8"))
    if (len(seen) != sum(d > 0 for d, _ in counts.values())
            or summary["calling_method"] != "frozen_peak_thresholds"
            or summary["called_cells"] != len(called)):
        raise ValueError("Missing CLI decisions or inconsistent summary")
    return called


def score(counts, labels, called):
    occupied = {b for b, (status, _) in labels.items() if status in ("occupied", "tag-supported")}
    empty = {b for b, (status, _) in labels.items() if status == "empty"}
    unknown = {b for b in counts if b not in occupied and b not in empty}

    def rate(keys):
        return proportion(len(keys & called), len(keys))

    def depth_rates(keys):
        return {
            f"{lo}-{hi - 1}" if hi is not None else f"{lo}+": rate(
                {b for b in keys if (depth := counts[b][0]) >= lo and (hi is None or depth < hi)}
            )
            for lo, hi in DEPTH_BINS
        }

    by_type = {}
    for barcode in occupied:
        by_type.setdefault(labels[barcode][1], set()).add(barcode)
    return {
        "count_barcodes": len(counts),
        "label_barcodes": len(labels),
        "call_count": len(called),
        "sensitivity": rate(occupied),
        "empty_call_rate": rate(empty),
        "observed_empty_call_rate": rate({b for b in empty if counts[b][0]}),
        "unknown": {"calls": len(unknown & called), "n": len(unknown)},
        "unlabelled_barcodes": len(set(counts) - labels.keys()),
        "sensitivity_by_depth": depth_rates(occupied),
        "empty_call_rate_by_depth": depth_rates(empty),
        "sensitivity_by_type": {
            name: {"overall": rate(keys), "by_depth": depth_rates(keys)}
            for name, keys in sorted(by_type.items())
        },
    }


def evaluate(binary, counts_path, labels_path, model_path, library, evidence, source):
    if not valid(library) or not source.strip() or any(ord(ch) < 32 for ch in source):
        raise ValueError("A library identifier and source are required")
    model_bytes = model_path.read_bytes()
    model = json.loads(model_bytes)
    if model["training_library"] == library:
        raise ValueError("Training and evaluation libraries must differ")
    counts = read_counts(counts_path, library)
    labels = read_labels(labels_path, library, evidence)
    missing = labels.keys() - counts.keys()
    if missing:
        raise ValueError(f"{len(missing)} labelled barcodes have no count row. Include verified zero rows.")
    occupancy = {status for status, _ in labels.values()}
    if evidence == "observed-occupancy" and not {"occupied", "empty"} <= occupancy:
        raise ValueError("Physical validation requires both occupied and empty labels")
    if evidence == "protein-proxy" and "tag-supported" not in occupancy:
        raise ValueError("Proxy validation requires tag-supported barcodes")
    called = check_cli(binary, counts, library, model_path, model)
    return {
        "library": library,
        "evidence": evidence,
        "source": source,
        "model": model,
        "model_sha256": hashlib.sha256(model_bytes).hexdigest(),
        **score(counts, labels, called),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("binary", "counts", "labels", "model"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--library", required=True)
    parser.add_argument("--evidence", choices=("observed-occupancy", "protein-proxy"), required=True)
    parser.add_argument("--source", required=True, help="Accession or source of the external labels")
    args = parser.parse_args()
    try:
        report = evaluate(args.binary, args.counts, args.labels, args.model,
                          args.library, args.evidence, args.source)
    except (ValueError, OSError, KeyError, csv.Error, subprocess.CalledProcessError) as error:
        parser.exit(1, f"{error}\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
