#!/usr/bin/env python3
"""Exercise metadata joins, coordinate collisions and consensus in the GEO checker."""

import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile


def run(binary, root):
    script = Path(__file__).with_name("check_geo_donor_peaks.py")
    driver = [sys.executable, "-B", script]
    (root / "hg19.sizes").write_text("".join(
        f"chr{i}\t100000\n" for i in [*range(1, 23), "X", "Y"]
    ))
    (root / "reference.bed").write_text("chr1\t5000\t5500\n")
    with gzip.open(root / "cells.gz", "wt") as cells:
        print("cellBarcode\tCondition\tExperiment\tDonor", file=cells)
        for donor in (1, 2):
            print(f"Control_1h_Donor{donor}_S1_BC0001_N01\tControl_1h\t"
                  f"Control_1hr_Donor{donor}_S1\tDonor{donor}", file=cells)

    for donor in (1, 2):
        with gzip.open(root / "fragments.gz", "wt") as records:
            for chrom in range(1, 23):
                for i in range(20):
                    start = 5000 + i
                    print(f"chr{chrom}\t{start}\t{start+1}\t"
                          f"Control_1hr_Donor{donor}_S1_BC0001_N01", file=records)
                    print(f"chr{chrom}\t{start}\t{start+1}\t"
                          f"Control_1hr_Donor{donor}_S1_BC0001_N01", file=records)
                    print(f"chr{chrom}\t{start}\t{start+1}\t"
                          f"Control_1hr_Donor{donor}_S1_BC0002_N01", file=records)
        args = [*driver, "call", binary, "fragments.gz", "hg19.sizes", "cells.gz",
                f"donor{donor}.bed", "--donor", f"Donor{donor}"]
        actual = json.loads(subprocess.check_output(args, cwd=root, text=True))
        assert actual["selected_rows"] == 440 and actual["source_rows"] == 1320
        assert actual["selected_cells"] == 1 and actual["peaks"] == 22
        thin = args.copy()
        thin[-3] = "sample.bed"
        thin.extend(["--subsample", "440", "330", "923"])
        report = json.loads(subprocess.check_output(thin, cwd=root, text=True))
        assert report["selected_rows"] == 330 and report["source_rows"] == 1320
        assert report["subsample"] == [440, 330, 923]
        thin[-7] = "replicate.bed"
        subprocess.check_output(thin, cwd=root)
        assert (root / "sample.bed").read_bytes() == (root / "replicate.bed").read_bytes()
        (root / "sample.bed").unlink()
        (root / "replicate.bed").unlink()
        for total in ("439", "441"):
            thin[-3] = total
            failure = subprocess.run(thin, cwd=root, text=True, capture_output=True)
            assert failure.returncode and "eligible fragments than declared" in failure.stderr
            assert not (root / "replicate.bed").exists()
        # One barcode swap leaves row count and widths intact but drops the called cells.
        altered = args.copy()
        altered[-1] = f"Donor{3-donor}"
        altered[-3] = "invalid.bed"
        fail = subprocess.run(altered, cwd=root, text=True, capture_output=True)
        assert fail.returncode != 0 and "missing 1 annotated cells" in fail.stderr
        assert not (root / "invalid.bed").exists()
    consensus = json.loads(subprocess.check_output(
        [*driver, "compare", binary, "reference.bed", "donor1.bed", "donor2.bed"],
        cwd=root, text=True))
    assert consensus["between_donor_jaccard"] == 1.0
    assert consensus["shared_bases"] == 11_000
    assert consensus["Donor1"]["study_jaccard"] == 1 / 22
    assert consensus["Donor1"]["bins_overlapping_study"] == 1
    assert consensus["Donor1"]["study_intervals_overlapping_calls"] == 1
    (root / "empty-a.bed").touch()
    (root / "empty-b.bed").touch()
    for other, expected in (("empty-b.bed", None), ("donor1.bed", 0.0)):
        result = json.loads(subprocess.check_output(
            [*driver, "compare", binary, "reference.bed", "empty-a.bed", other],
            cwd=root, text=True))
        assert result["shared_bases"] == 0
        assert result["between_donor_jaccard"] == expected
        assert result["Donor1"]["study_jaccard"] == 0.0
    from check_geo_donor_peaks import hit_count
    assert hit_count([("c", 0, 5), ("c", 5, 7), ("c", 7, 10)],
                     {"c": [(5, 7)]}) == 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        run(args.binary.resolve(), Path(directory))
    print("GEO metadata, duplicate handling and consensus fixture passed.")


if __name__ == "__main__":
    main()
