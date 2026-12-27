#!/usr/bin/env python3
"""Recover independently assigned spleen plate controls from E-MTAB-6714."""

import argparse
import csv
from decimal import Decimal
from pathlib import Path
import re
import sys


# The study's Supplementary Figure 3 notebook marks these wells before
# applying any sequencing depth or alignment quality thresholds.
PLATE_WELLS = {1: 96, 2: 96, **dict.fromkeys(range(3, 12), 384)}
EMPTY_WELLS = {
    1: {96}, 2: {96}, 3: {366, 372, 378, 384}, 4: {366, 372, 378, 384},
    **{plate: {384} for plate in range(5, 12)},
}
WELL_ID = re.compile(r"(mSp_rep([0-9]+))_([0-9]{3})")


def build_panel(sdrf_path, depth_path):
    expected = {f"mSp_rep{plate}_{well:03d}"
                for plate, count in PLATE_WELLS.items() for well in range(1, count + 1)}
    metadata = {}
    with sdrf_path.open(encoding="utf-8-sig", newline="") as handle:
        table = csv.DictReader(handle, delimiter="\t")
        required = {"Source Name", "Comment[ENA_RUN]", "Comment[SUBMITTED_FILE_NAME]",
                    "Characteristics[cell type]"}
        if not required.issubset(table.fieldnames or ()):
            raise ValueError("Missing fields in the plate accession table")
        for row in table:
            barcode = row["Source Name"]
            if not barcode or not barcode.startswith("mSp_rep"):
                continue
            run = row["Comment[ENA_RUN]"]
            accession, mates = metadata.setdefault(barcode, (run, set()))
            filename = row["Comment[SUBMITTED_FILE_NAME]"]
            if (accession != run or not re.fullmatch(r"ERR[0-9]+", run or "")
                    or row["Characteristics[cell type]"] != "splenocyte"
                    or filename not in {f"{barcode}_r1.fq.gz", f"{barcode}_r2.fq.gz"}
                    or filename in mates):
                raise ValueError(f"Conflicting spleen metadata for {barcode}")
            mates.add(filename)
    if (set(metadata) != expected or any(len(mates) != 2 for _, mates in metadata.values())
            or len({run for run, _ in metadata.values()}) != len(expected)):
        raise ValueError("Incomplete or inconsistent accession table for the 11 spleen plates")

    depths = {}
    with depth_path.open(encoding="utf-8-sig", newline="") as handle:
        table = csv.DictReader(handle, delimiter="\t")
        if table.fieldnames != ["cell", "uniq_frags"]:
            raise ValueError("Unexpected nuclear depth table")
        for row in table:
            barcode = row["cell"]
            if not row["uniq_frags"]:
                raise ValueError(f"Missing nuclear depth for {barcode}")
            value = Decimal(row["uniq_frags"])
            if (barcode in depths or None in row or not value.is_finite()
                    or value < 0 or value % 1):
                raise ValueError(f"Invalid or duplicate nuclear depth for {barcode}")
            depths[barcode] = int(value)
    if set(depths) != expected:
        raise ValueError("Nuclear depth and physical plate wells do not match")

    for name in sorted(expected):
        library, plate, well = WELL_ID.fullmatch(name).groups()
        yield (library, name, depths[name],
               "background" if int(well) in EMPTY_WELLS[int(plate)] else "cell")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sdrf", type=Path)
    parser.add_argument("nuclear_depth", type=Path)
    args = parser.parse_args()
    try:
        rows = list(build_panel(args.sdrf, args.nuclear_depth))
    except (ArithmeticError, ValueError, KeyError, OSError) as error:
        parser.exit(1, f"{error}\n")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("library", "barcode", "fragments", "label"))
    writer.writerows(rows)


if __name__ == "__main__":
    main()
