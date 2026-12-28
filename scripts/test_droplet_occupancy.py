"""Regression checks for external droplet scoring through the public CLI."""

import argparse
import gzip
from pathlib import Path
import json
import subprocess
import sys
from tempfile import TemporaryDirectory

from prepare_phage_droplet_labels import label, prepare


def verify(binary, scratch):
    driver = Path(__file__).with_name("check_droplet_occupancy.py")
    counts, labels, model = (scratch / name for name in ("counts.tsv", "labels.tsv", "model.json"))
    counts.write_text("library\tbarcode\tfragments\tfragments_in_peaks\n"
                      "eval\tA\t100\t50\neval\tC\t100\t49\neval\tB\t300\t150\n"
                      "eval\tD\t0\t0\neval\tE\t0\t0\neval\tF\t100\t70\n"
                      "eval\tG\t30\t10\neval\tH\t100\t90\n")
    header = "library\tbarcode\toccupancy\tcell_type\n"
    truth = ("eval\tG\toccupied\tminority\neval\tB\tempty\tNA\neval\tD\toccupied\tminority\n"
             "eval\tA\toccupied\tcommon\neval\tE\tempty\tNA\neval\tC\toccupied\tcommon\n"
             "eval\tF\tunknown\tNA\n")
    labels.write_text(header + truth)
    configuration = dict(schema_version=1, training_library="train", label_source="fixture",
                         minimum_hits=50, minimum_frip_percent=50, training_cells=10,
                         training_background=10000, training_fpr_upper=0.0008, maximum_fpr=0.001,
                         confidence=0.95)
    model.write_text(json.dumps(configuration))
    command = [sys.executable, "-B", driver, binary, counts, labels, model,
               "--library", "eval", "--source", "fixture", "--evidence", "observed-occupancy"]
    report = json.loads(subprocess.check_output(command, text=True))
    assert report["sensitivity"]["n"] == 4 and report["sensitivity"]["events"] == 1
    assert report["empty_call_rate"]["n"] == 2 and report["empty_call_rate"]["events"] == 1
    assert report["observed_empty_call_rate"]["rate"] == 1
    assert report["unknown"] == {"calls": 2, "n": 2} and report["unlabelled_barcodes"] == 1
    assert report["sensitivity_by_depth"]["0-0"]["n"] == 1
    assert report["sensitivity_by_type"]["minority"]["by_depth"]["0-0"]["n"] == 1
    assert report["sensitivity_by_type"]["minority"]["overall"]["rate"] == 0
    assert report["sensitivity_by_type"]["common"]["overall"]["rate"] == 0.5
    assert report["sensitivity_by_type"]["common"]["overall"]["interval"][0] > 0

    def fails(command, message):
        completed = subprocess.run(command, capture_output=True, text=True)
        assert completed.returncode != 0 and message in completed.stderr, completed.stderr

    for row, message in (
        ("eval\tA\toccupied\tcommon\n", "repeated library/barcode"),
        ("eval\tI\toccupied\tcommon\n", "no count row"),
        ("other\tI\toccupied\tcommon\n", "repeated library/barcode"),
        ("eval\tI\tempty\tcommon\n", "Only positive"),
    ):
        labels.write_text(header + truth + row)
        fails(command, message)
    labels.write_text(header + truth)
    proxy_truth = truth.replace("\toccupied\t", "\ttag-supported\t")
    labels.write_text(header + proxy_truth)
    fails(command[:-1] + ["protein-proxy"], "cannot establish an empty droplet")
    labels.write_text(header + "".join(row for row in truth.splitlines(keepends=True) if "\tempty\t" not in row))
    fails(command, "both occupied and empty labels")
    labels.write_text(labels.read_text().replace("\toccupied\t", "\ttag-supported\t"))
    fails(command, "Invalid occupancy label")
    proxy = json.loads(subprocess.check_output(command[:-1] + ["protein-proxy"], text=True))
    assert proxy["empty_call_rate"]["n"] == 0 and proxy["empty_call_rate"]["rate"] is None
    configuration["training_library"] = "eval"
    model.write_text(json.dumps(configuration))
    fails(command, "must differ")

    assert label({"NB19": 50, "NB44": 50, "NB17": 49, "NB25": 0}) == "GFP-spike-in"
    assert label({"NB19": 49, "NB44": 50, "NB17": 0, "NB25": 0}) is None
    assert label({"NB19": 0, "NB44": 49, "NB17": 50, "NB25": 49}) == "CD4-tag"
    assert label({"NB19": 0, "NB44": 0, "NB17": 50, "NB25": 50}) is None


def verify_phage_join(root):
    tags = root / "tags.tsv.gz"
    metrics = root / "metrics.csv.gz"
    barcode = "ACGTACGTACGTACGT"
    with gzip.open(tags, "wt") as handle:
        handle.write("V1\tNB19\tNB44\tNB17\tNB25\n")
        handle.write(f"{barcode}\t50\t50\t0\t0\n")
    header = "barcode,passed_filters,peak_region_fragments,is__cell_barcode,NB19,NB44,NB17,NB25\n"
    merged = f"{barcode}-1,0,0,0,50,50,0,0\n"
    with gzip.open(metrics, "wt") as handle:
        handle.write(header + "NO_BARCODE,100,30,0,0,0,0,0\n" + merged)
    labelled, accounting = prepare(metrics, tags)
    assert labelled == {f"{barcode}-1": (0, 0, "GFP-spike-in")}
    assert accounting["producer_calls_in_tag_positive_rows"] == 0
    assert accounting["excluded_aggregate_rows"] == 1
    for alteration, diagnostic in ((merged.replace(",50,50,", ",51,50,"), "disagrees"),
                                   (merged * 2, "repeated"), ("", "missing from")):
        with gzip.open(metrics, "wt") as handle:
            handle.write(header + alteration)
        try:
            prepare(metrics, tags)
        except ValueError as error:
            assert diagnostic in str(error)
        else:
            raise AssertionError("Accepted a corrupted cross-assay join")
    assert label({"NB19": 50, "NB44": 50, "NB17": 10, "NB25": 0}, 50, 5) == "GFP-spike-in"
    assert label({"NB19": 50, "NB44": 50, "NB17": 11, "NB25": 0}, 50, 5) is None
    assert label({"NB19": 500, "NB44": 500, "NB17": 50, "NB25": 0}, 500, 5) is None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as scratch:
        verify(args.binary.resolve(), Path(scratch))
        verify_phage_join(Path(scratch))
    print("Verified physical and proxy droplet label scoring through the public CLI")


if __name__ == "__main__":
    main()
