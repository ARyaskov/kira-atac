#!/usr/bin/env python3
"""Verify independent peak recovery at the CLI with a base-by-base oracle."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def write_rows(path, intervals):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt") as stream:
        for chrom, start, end in intervals:
            stream.write(f"{chrom}\t{start}\t{end}\n")


def bases(intervals):
    return [{(chrom, base) for base in range(start, end)}
            for chrom, start, end in intervals if chrom != "chrX"]


def exercise(root):
    sizes = root / "sizes"
    sizes.write_text("".join(f"chr{i}\t100\n" for i in range(1, 23)) + "chrX\t50\n")
    positive = root / "positive.bed.gz"
    calls = root / "calls.bed"
    empty = root / "empty.bed"
    empty.touch()
    reference = [("chr1", 5, 7), ("chr2", 0, 6), ("chr1", 0, 4), ("chr1", 9, 12),
                 ("chr1", 10, 12), ("chrX", 10, 20)]
    candidate = [("chr1", 7, 10), ("chr1", 3, 5), ("chr1", 8, 9), ("chr2", 3, 5),
                 ("chrX", 10, 20)]
    write_rows(positive, reference)
    write_rows(calls, candidate)
    driver = [sys.executable, "-B", Path(__file__).with_name("check_external_peak_recovery.py"),
              "--sizes", sizes, "--assembly", "fixture", "--calls", f"sample={calls}"]
    args = [*driver, "--reference", f"orthogonal={positive}", "--calls", f"empty={empty}"]
    result = json.loads(subprocess.check_output(args, text=True))
    by_call = result["callsets"]
    ref_bases, call_bases = bases(reference), bases(candidate)
    ref_union, call_union = set.union(*ref_bases), set.union(*call_bases)
    shared = len(ref_union & call_union)
    ref_hits = sum(bool(site & call_union) for site in ref_bases)
    midpoint_hits = sum((chrom, (start + end) // 2) in call_union
                        for chrom, start, end in reference if chrom != "chrX")
    assert result["assembly"] == "fixture"
    assert result["chromosome_sizes_sha256"] == sha256(sizes.read_bytes()).hexdigest()
    assert result["references"]["orthogonal"]["excluded_intervals"] == 1
    assert by_call["sample"]["autosomal_bases"] == len(call_union)
    assert by_call["sample"]["excluded_intervals"] == 1
    assert by_call["sample"]["recovery"]["orthogonal"] == {
        "reference_intervals_recovered": ref_hits,
        "reference_interval_recall": ref_hits / len(ref_bases),
        "reference_midpoints_recovered": midpoint_hits,
        "reference_midpoint_recall": midpoint_hits / len(ref_bases),
        "reference_bases_recovered": shared,
        "reference_base_recall": shared / len(ref_union),
        "called_intervals_supported": sum(bool(site & ref_union) for site in call_bases),
    }
    assert not any(by_call["empty"]["recovery"]["orthogonal"].values())

    def rejected(command, expected):
        result = subprocess.run(command, text=True, capture_output=True)
        assert result.returncode != 0 and expected in result.stderr
        assert not result.stdout

    rejected([*args, "--calls", f"sample={empty}"], "require unique labels")
    rejected([*driver, "--reference", f"orthogonal={empty}"], "no autosomal positive")
    for invalid, reason in [
        ([("chr1", 0, 101)], "disagrees with chromosome sizes"),
        ([("1", 0, 2)], "disagrees with chromosome sizes"),
        ([("chr1", 3, 3)], "invalid BED interval"),
        ([("chr1", 0, 2)] * 2, "duplicate BED interval"),
    ]:
        write_rows(calls, invalid)
        rejected(args, reason)


if __name__ == "__main__":
    with TemporaryDirectory() as path:
        exercise(Path(path))
    print("External peak recovery fixture passed")
