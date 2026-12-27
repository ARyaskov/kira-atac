"""Compare KATAC queries and feature matrices against kira-intervals joins."""

import argparse
from collections import Counter, defaultdict
import gzip
import random
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def run(binary, root, *arguments):
    return subprocess.check_output([binary, *arguments], cwd=root, text=True)


def fixture(root):
    rng = random.Random(6719)
    fragments = [
        ("chr1", 1, 3, "touch", 2),
        ("chr1", 3, 4, "one-base", 3),
        ("chr1", 3, 8, "tied", 9),
        ("chr1", 3, 8, "tied-b", 1),
        ("chr1", 2**32 + 8, 2**32 + 41, "wide", 5),
    ]
    for i in range(100):
        start = rng.randrange(150)
        fragments.append((f"chr{1 + i % 2}", start, start + rng.randrange(1, 20),
                          f"b{i % 19}", 1 + i % 4))
    fragments = sorted(set(fragments))
    queries = [
        ("chr1", 3, 8, "A"), ("chr1", 0, 3, "B"), ("chr1", 3, 8, "A-copy"),
        ("chr2", 1, 60, "C"), ("chr0", 0, 1000, "absent"),
        ("chr1", 2**32, 2**32 + 30, "wide"),
    ]
    for i in range(39):
        start = rng.randrange(150)
        queries.append((f"chr{1 + i % 3}", start, start + rng.randrange(1, 10), f"q{i}"))
    (root / "fragments.tsv").write_text("".join(
        "\t".join(map(str, row)) + "\n" for row in reversed(fragments)
    ))
    (root / "fragments.bed").write_text("".join(
        f"{chrom}\t{start}\t{end}\t{index}\n"
        for index, (chrom, start, end, _barcode, _support) in enumerate(fragments)
    ))
    (root / "peaks.bed").write_text("".join("\t".join(map(str, row)) + "\n" for row in queries))
    return fragments, queries


def verify(atac, intervals, root):
    fragments, queries = fixture(root)
    output = run(intervals, root, "intersect", "-a", "peaks.bed", "-b", "fragments.bed", "-wo")
    joined = defaultdict(list)
    expected = {}
    for line in output.splitlines():
        left, start, end, peak, right, frag_start, frag_end, record, bases = line.split("\t")
        start, end, frag_start, frag_end, record, bases = map(
            int, (start, end, frag_start, frag_end, record, bases)
        )
        assert left == right and fragments[record][:3] == (right, frag_start, frag_end)
        assert bases == min(end, frag_end) - max(start, frag_start) > 0
        key = peak, record
        assert key not in expected
        expected[key] = bases
        joined[peak].append(record)

    # A deliberately simple exhaustive predicate distinguishes missing joins,
    # duplicate rows, and off-by-one intersection boundaries in either tool.
    exhaustive = {
        (peak, index): min(end, frag_end) - max(start, frag_start)
        for left, start, end, peak in queries
        for index, (right, frag_start, frag_end, _cell, _support) in enumerate(fragments)
        if left == right and start < frag_end and frag_start < end
    }
    assert expected == exhaustive

    run(atac, root, "import-fragments", "--input", "fragments.tsv", "--out", "cache",
        "--coordinates", "tn5-adjusted", "--sample", "s", "--library", "l",
        "--reference", "fixture")
    query = run(atac, root, "query", "--input", "cache", "--regions", "peaks.bed", "--output", "-")
    hit_order = [fragments[i] for _, _, _, peak in queries for i in sorted(joined[peak])]
    expected_query = "".join("\t".join(map(str, row)) + "\n" for row in hit_order)
    assert query == expected_query

    for strategy in ("fragment", "coverage", "insertion", "paired-insertion", "binary"):
        for weighted in (False, True):
            if weighted and strategy == "binary":
                continue
            name = f"{strategy}-{weighted}"
            expected = Counter()
            for _, start, end, peak in queries:
                for i in joined[peak]:
                    _, frag_start, frag_end, barcode, support = fragments[i]
                    cuts = sum(start <= pos < end for pos in (frag_start, frag_end - 1))
                    scalar = {"fragment": 1, "coverage": exhaustive[peak, i], "insertion": cuts,
                              "paired-insertion": int(cuts == 2), "binary": 1}[strategy]
                    key = peak, barcode
                    if strategy == "binary":
                        expected[key] = 1
                    elif scalar:
                        expected[key] += scalar * (support if weighted else 1)
            extra = ["--weight-by-support"] if weighted else []
            run(atac, root, "matrix", "--input", "cache", "--type", "peaks", "--features",
                "peaks.bed", "--counting", strategy, "--out", name, *extra)
            with gzip.open(root / name / "barcodes.tsv.gz", "rt") as labels:
                barcodes = labels.read().splitlines()
            with gzip.open(root / name / "features.tsv.gz", "rt") as labels:
                peaks = [row.split("\t")[0] for row in labels]
            assert peaks == [row[3] for row in queries]
            assert barcodes == sorted({row[3] for row in fragments})
            with gzip.open(root / name / "matrix.mtx.gz", "rt") as matrix:
                assert matrix.readline() == "%%MatrixMarket matrix coordinate integer general\n"
                assert tuple(map(int, matrix.readline().split())) == (
                    len(peaks), len(barcodes), len(expected)
                )
                result = {}
                for row, column, value in (map(int, line.split()) for line in matrix):
                    key = peaks[row - 1], barcodes[column - 1]
                    assert key not in result
                    result[key] = value
            assert result == expected, name
    print(f"Verified {len(exhaustive)} joins, ordered KATAC hits and nine exact sparse matrices.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atac", type=Path)
    parser.add_argument("intervals", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        verify(args.atac.resolve(strict=True), args.intervals.resolve(strict=True), Path(directory))
