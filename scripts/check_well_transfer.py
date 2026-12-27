#!/usr/bin/env python3
"""Exercise strict empty-control thresholds with held-out plates and held-out animals."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from check_independent_atac_plates import build_panel


def mouse_ids(sdrf):
    donors = defaultdict(set)
    with sdrf.open(encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = row["Source Name"]
            if name.startswith("mSp_rep"):
                donors[name.rsplit("_", 1)[0]].add(row["Characteristics[individual]"])
    if any(len(values) != 1 or not all(values) for values in donors.values()):
        raise ValueError("A plate lacks a unique animal ID")
    result = {key: next(iter(names)) for key, names in donors.items()}
    if len(result) != 11 or len(set(result.values())) != 2:
        raise ValueError("Unexpected donor layout")
    return result


def save(path, rows):
    with path.open("w") as out:
        out.write("library\tbarcode\tnuclear_pairs\n")
        for lib, barcode, depth, _ in rows:
            out.write(f"{lib}\t{barcode}\t{depth}\n")


def validate(binary, sdrf, table):
    data = list(build_panel(sdrf, table))
    donors = mouse_ids(sdrf)
    results = {}
    for design in ("plate", "animal"):
        folds = []
        for library, animal in sorted(donors.items()):
            target = [row for row in data if row[0] == library]
            controls = [row for row in data if row[3] == "background" and row[0] != library
                        and (design == "plate" or donors[row[0]] != animal)]
            with TemporaryDirectory() as tmp:
                root = Path(tmp)
                save(root / "target", target)
                save(root / "controls", controls)
                out = root / "out"
                subprocess.run([binary, "call-wells", "--input", root / "target",
                                "--empty-wells", root / "controls", "--out", out],
                               check=True, stderr=subprocess.PIPE, text=True)
                summary = json.loads((out / "well_selection.json").read_text())
                names = (out / "barcodes.tsv").read_text().splitlines()
                with (out / "well_decisions.tsv").open() as handle:
                    decisions = list(csv.DictReader(handle, delimiter="\t"))
                # Verify every key against all negative controls, including ties.
                expected = {b for _, b, d, _ in target if all(d > x[2] for x in controls)}
                assert names == sorted(expected)
                assert len(decisions) == len(target)
                for actual, (_, name, depth, _) in zip(decisions, target, strict=True):
                    assert actual == dict(library=library, barcode=name, nuclear_pairs=str(depth),
                                          above_empty_maximum=str(name in expected).lower())
                assert summary["empty_wells"] == len(controls)
                assert summary["maximum_empty_nuclear_pairs"] == max(x[2] for x in controls)
                tally = Counter((label, b in expected) for _, b, _, label in target)
                folds.append(dict(plate=library, animal=animal, max_control=max(x[2] for x in controls),
                                  tp=tally["cell", True], fn=tally["cell", False],
                                  fp=tally["background", True], tn=tally["background", False]))
        results[design] = {key: sum(fold[key] for fold in folds) for key in ("tp", "fn", "fp", "tn")}
        results[design]["folds"] = folds
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("sdrf", type=Path)
    parser.add_argument("nuclear_depth", type=Path)
    args = parser.parse_args()
    print(json.dumps(validate(args.binary, args.sdrf, args.nuclear_depth), indent=2))
