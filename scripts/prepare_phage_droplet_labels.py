#!/usr/bin/env python3
"""Join the independent PHAGE-ATAC spike-mix tag and ATAC count tables."""

import argparse
import csv
import gzip
import json
from pathlib import Path

from check_droplet_occupancy import COUNT_HEADER, LABEL_HEADER

LIBRARY = "GSE172920-SpikeMix"
TAG_FLOOR = 50
GFP = ("NB19", "NB44")
T_CELL = ("NB17", "NB25")
TAG_FIELDS = GFP + T_CELL


def supports(signal, other, minimum, ratio):
    return (min(signal) >= minimum and max(other) < TAG_FLOOR
            and min(signal) >= ratio * max(other))


def label(counts, minimum=TAG_FLOOR, ratio=1):
    gfp = [counts[tag] for tag in GFP]
    cd4, cd8 = (counts[tag] for tag in T_CELL)
    if supports(gfp, [cd4, cd8], minimum, ratio):
        return "GFP-spike-in"
    if supports([cd4], [*gfp, cd8], minimum, ratio):
        return "CD4-tag"
    if supports([cd8], [*gfp, cd4], minimum, ratio):
        return "CD8-tag"
    return None


def integers(row, fields):
    values = [row[key] for key in fields]
    if any(not value or not value.isascii() or not value.isdecimal() for value in values):
        raise ValueError(f"Invalid count in {row}")
    return list(map(int, values))


def independent_tags(path, minimum, ratio):
    selected, seen = {}, set()
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", strict=True):
            raw = row["V1"]
            if len(raw) != 16 or set(raw) - set("ACGT") or raw in seen:
                raise ValueError(f"Invalid or repeated PHAGE-ATAC barcode {raw}")
            seen.add(raw)
            counts = dict(zip(TAG_FIELDS, integers(row, TAG_FIELDS), strict=True))
            if group := label(counts, minimum, ratio):
                selected[raw + "-1"] = counts, group
    return selected, len(seen)


def prepare(metrics, tags, minimum=TAG_FLOOR, ratio=1):
    if minimum < TAG_FLOOR or ratio < 1:
        raise ValueError("Minimum tag count must be at least 50 and the tag ratio at least one")
    selected, tag_count = independent_tags(tags, minimum, ratio)
    tagged_rows = {}
    observed, seen, aggregate_rows = 0, set(), 0
    with gzip.open(metrics, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, strict=True):
            barcode = row["barcode"]
            if barcode == "NO_BARCODE" and not aggregate_rows:
                aggregate_rows += 1
                continue
            if (len(barcode) != 18 or not barcode.endswith("-1")
                    or set(barcode[:-2]) - set("ACGT") or barcode in seen):
                raise ValueError(f"Invalid or repeated joined barcode {barcode}")
            seen.add(barcode)
            if barcode not in selected:
                continue
            counts, group = selected.pop(barcode)
            if integers(row, TAG_FIELDS) != [counts[k] for k in TAG_FIELDS]:
                raise ValueError(f"Joined table disagrees with the independent tag table for {barcode}")
            depth, hits, producer_flag = integers(row, ("passed_filters", "peak_region_fragments", "is__cell_barcode"))
            if not 0 <= hits <= depth or producer_flag not in (0, 1):
                raise ValueError(f"Invalid PHAGE-ATAC counts for {barcode}")
            tagged_rows[barcode] = depth, hits, group
            observed += producer_flag
    if selected or not tagged_rows:
        raise ValueError(f"No positives or {len(selected)} tagged barcodes missing from the author's outer join")
    return tagged_rows, {"source_rows": len(seen), "tag_rows": tag_count,
                         "tag_positive_rows": len(tagged_rows), "producer_calls_in_tag_positive_rows": observed,
                         "excluded_aggregate_rows": aggregate_rows,
                         "minimum_tag_count": minimum, "minimum_tag_ratio": ratio}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("metrics", "tags", "counts_out", "labels_out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--minimum-tag-count", type=int, default=TAG_FLOOR)
    parser.add_argument("--minimum-tag-ratio", type=int, default=1)
    args = parser.parse_args()
    rows, accounting = prepare(args.metrics, args.tags, args.minimum_tag_count, args.minimum_tag_ratio)
    with args.counts_out.open("x", encoding="utf-8", newline="") as counts, \
         args.labels_out.open("x", encoding="utf-8", newline="") as labels:
        counts_writer = csv.writer(counts, delimiter="\t", lineterminator="\n")
        labels_writer = csv.writer(labels, delimiter="\t", lineterminator="\n")
        counts_writer.writerow(COUNT_HEADER)
        labels_writer.writerow(LABEL_HEADER)
        for barcode, (depth, hits, group) in sorted(rows.items()):
            counts_writer.writerow([LIBRARY, barcode, depth, hits])
            labels_writer.writerow([LIBRARY, barcode, "tag-supported", group])
    print(json.dumps(accounting, indent=2))


if __name__ == "__main__":
    main()
