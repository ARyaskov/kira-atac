#!/usr/bin/env python3
"""Regression checks for the accession join and independent well identification."""

import csv
import io
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def run(directory):
    accession = directory / "accession.tsv"
    depth = directory / "depth.tsv"
    script = Path(__file__).with_name("check_independent_atac_plates.py")
    metadata = [
        ["Source Name", "Comment[ENA_RUN]", "Comment[SUBMITTED_FILE_NAME]",
         "Characteristics[cell type]", "Characteristics[post-analysis well quality]"]
    ]
    entries = [["cell", "uniq_frags"]]
    i = 0
    for plate, n in enumerate([96, 96] + [384] * 9, 1):
        for well in range(1, n + 1):
            barcode = f"mSp_rep{plate}_{well:03}"
            i += 1
            for mate in (1, 2):
                metadata.append([barcode, f"ERR{i}", f"{barcode}_r{mate}.fq.gz",
                                 "splenocyte", "fail" if well == 1 else "pass"])
            entries.append([barcode, str(i)])

    def save(path, rows):
        with path.open("w", newline="") as out:
            csv.writer(out, delimiter="\t").writerows(rows)

    def extract():
        return subprocess.run([sys.executable, "-B", script, accession, depth],
                              text=True, capture_output=True, check=False)

    save(accession, metadata)
    save(depth, entries[:1] + list(reversed(entries[1:])))
    actual = extract()
    assert actual.returncode == 0, actual.stderr
    plate = {x["barcode"]: x for x in csv.DictReader(io.StringIO(actual.stdout), delimiter="\t")}
    control_ids = {barcode for barcode, row in plate.items() if row["label"] == "background"}
    assert control_ids == {
        "mSp_rep1_096", "mSp_rep2_096", "mSp_rep3_366", "mSp_rep3_372",
        "mSp_rep3_378", "mSp_rep3_384", "mSp_rep4_366", "mSp_rep4_372",
        "mSp_rep4_378", "mSp_rep4_384", "mSp_rep5_384", "mSp_rep6_384",
        "mSp_rep7_384", "mSp_rep8_384", "mSp_rep9_384", "mSp_rep10_384", "mSp_rep11_384",
    }
    assert len(plate) == 3648
    assert plate["mSp_rep1_001"]["label"] == "cell"
    assert plate["mSp_rep1_096"]["fragments"] == "96"
    assert plate["mSp_rep2_001"]["fragments"] == "97"

    save(accession, metadata[:2] + [metadata[1]] + metadata[3:])
    failed = extract()
    assert failed.returncode != 0 and "Conflicting spleen metadata" in failed.stderr
    assert not failed.stdout
    save(accession, metadata)

    save(depth, entries[:-1] + [["unknown", "12"]])
    failed = extract()
    assert failed.returncode != 0 and "do not match" in failed.stderr
    save(depth, entries + [entries[1]])
    failed = extract()
    assert failed.returncode != 0 and "duplicate nuclear depth" in failed.stderr
    save(depth, entries[:-1] + [[entries[-1][0], "4.5"]])
    failed = extract()
    assert failed.returncode != 0 and "Invalid or duplicate nuclear depth" in failed.stderr


if __name__ == "__main__":
    with TemporaryDirectory() as work:
        run(Path(work))
    print("Verified physical plate assignments and strict accession joins")
