"""Check original Cell Ranger ARC labels and a bounded prefix of count entries."""

import argparse
import gzip
from pathlib import Path
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory


def fixture(stream, root, limit):
    """Retain all feature rows and original barcodes referenced in the prefix."""
    with tarfile.open(fileobj=stream, mode="r|*") as archive:
        for item in archive:
            name = Path(item.name).name
            if name not in {"matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"}:
                continue
            with archive.extractfile(item) as compressed, gzip.GzipFile(fileobj=compressed) as data:
                if name == "matrix.mtx.gz":
                    banner = data.readline()
                    assert banner == b"%%MatrixMarket matrix coordinate integer general\n"
                    line = data.readline()
                    while line.startswith(b"%"):
                        line = data.readline()
                    rows, _, _ = map(int, line.split())
                    entries = []
                    for _, record in zip(range(limit), data):
                        entries.append(tuple(map(int, record.split())))
                else:
                    lines = data.read().splitlines(keepends=True)
                    if name == "features.tsv.gz":
                        features = lines
                    else:
                        barcodes = lines
    assert entries and len(features) == rows
    selected = sorted({col for _, col, _ in entries})
    columns = {original: new for new, original in enumerate(selected, 1)}
    assert all(1 <= original <= len(barcodes) for original in selected)
    barcodes = [barcodes[i - 1] for i in selected]
    for name, values in [("features.tsv.gz", features), ("barcodes.tsv.gz", barcodes)]:
        with gzip.open(root / name, "wb") as target:
            target.writelines(values)
    counts = {(row, columns[column]): value for row, column, value in entries}
    assert len(counts) == len(entries)
    with gzip.open(root / "matrix.mtx.gz", "wb") as target:
        target.write(banner)
        target.write(f"{rows} {len(barcodes)} {len(counts)}\n".encode())
        for (row, col), value in counts.items():
            target.write(f"{row} {col} {value}\n".encode())
    return barcodes, features, counts


def verify(binary, stream, root, limit):
    source = root / "source"
    source.mkdir()
    barcodes, features, counts = fixture(stream, source, limit)
    subprocess.run(
        [binary, "import-matrix", "--format", "10x-arc", "--input", source,
         "--sample", "PBMC", "--library", "Multiome", "--reference", "GRCh38",
         "--barcode-state", "filtered", "--out", "paired"], cwd=root, check=True
    )
    subprocess.run(
        [binary, "export-matrix", "--format", "10x-arc", "--input", "paired",
         "--out", "restored"], cwd=root, check=True
    )
    restored = root / "restored"
    for name, expected in [("barcodes.tsv.gz", barcodes), ("features.tsv.gz", features)]:
        with gzip.open(restored / name, "rb") as file:
            assert file.read().splitlines(keepends=True) == expected, name
    with gzip.open(restored / "matrix.mtx.gz", "rb") as file:
        assert file.readline() == b"%%MatrixMarket matrix coordinate integer general\n"
        assert tuple(map(int, file.readline().split())) == (len(features), len(barcodes), len(counts))
        actual = {}
        for line in file:
            row, col, value = map(int, line.split())
            actual[row, col] = value
        assert counts == actual
    print(f"Original ARC feature rows: {len(features):,}, prefix counts: {len(counts):,}, "
          f"barcodes represented: {len(barcodes):,}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("archive", help="original filtered_feature_bc_matrix.tar.gz or - for stdin")
    parser.add_argument("--entries", type=int, default=100_000)
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        if args.archive == "-":
            verify(args.binary.resolve(), sys.stdin.buffer, Path(work), args.entries)
        else:
            with open(args.archive, "rb") as file:
                verify(args.binary.resolve(), file, Path(work), args.entries)
