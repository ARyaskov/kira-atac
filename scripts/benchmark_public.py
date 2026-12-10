"""Verify and time a bounded public 10x ATAC BGZF byte-range fixture."""

import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
import tempfile

from benchmark import require, sha256_file, timed, tsv, verify_matrix

SOURCE = (
    "https://cf.10xgenomics.com/samples/cell-atac/2.0.0/atac_pbmc_500_nextgem/"
    "atac_pbmc_500_nextgem_fragments.tsv.gz"
)
REGION = ("chr1", 10000, 11500)
STRIDE = 1_000_000
WIDTH = 4096
FEATURE_COUNT = 200
PREFIX_SHA256 = "87903903d66fb05b14dac598ed14e87dfd6dad41be9467cc261d543d37169978"


def truncate_bgzf(prefix, destination):
    data = prefix.read_bytes()
    require(hashlib.sha256(data).hexdigest() == PREFIX_SHA256, "Public byte-range checksum differs")
    offset = last_line_end = 0
    while offset + 18 <= len(data):
        require(data[offset:offset + 4] == b"\x1f\x8b\x08\x04", "Expected a BGZF header")
        extra = offset + 12
        extra_end = extra + int.from_bytes(data[offset + 10:extra], "little")
        if extra_end > len(data):
            break
        block_size = None
        while extra + 4 <= extra_end:
            kind = data[extra:extra + 2]
            length = int.from_bytes(data[extra + 2:extra + 4], "little")
            extra += 4
            if kind == b"BC" and length == 2:
                block_size = int.from_bytes(data[extra:extra + 2], "little") + 1
            extra += length
        require(extra == extra_end and block_size is not None and block_size >= 26, "Missing BGZF block size")
        end = offset + block_size
        if end > len(data):
            break
        payload = gzip.decompress(data[offset:end])
        if payload.endswith(b"\n"):
            last_line_end = end
        offset = end
    require(last_line_end > 0, "No complete line-ending BGZF block in the byte range")
    destination.write_bytes(data[:last_line_end])


def expected_fragments(fragments, peaks):
    peak_ids = [f"chr1:{index * STRIDE}-{index * STRIDE + WIDTH}" for index in range(FEATURE_COUNT)]
    with peaks.open("wb") as output:
        for index, feature in enumerate(peak_ids):
            output.write(tsv(("chr1", index * STRIDE, index * STRIDE + WIDTH, feature)))

    barcode_ids = set()
    query = Counter()
    counts = Counter()
    fragments_seen = support = 0
    payload_digest = hashlib.sha256()
    with gzip.open(fragments, "rb") as data:
        for row in data:
            payload_digest.update(row)
            if row.startswith(b"#"):
                continue
            chrom, left, right, barcode, multiplicity = row.decode("ascii").rstrip("\n").split("\t")
            start, end = int(left), int(right)
            require(chrom == "chr1" and 0 <= start < end and int(multiplicity) > 0, "Unexpected fragment")
            barcode_ids.add(barcode)
            fragments_seen += 1
            support += int(multiplicity)
            if start < REGION[2] and end > REGION[1]:
                query[row] += 1
            for cut in (start, end - 1):
                feature, within = divmod(cut, STRIDE)
                if feature < len(peak_ids) and within < WIDTH:
                    counts[(peak_ids[feature], barcode)] += 1
    return sorted(barcode_ids), peak_ids, query, counts, fragments_seen, support, payload_digest.hexdigest()


def run(binary, prefix, directory, repetitions, snapatac):
    fragments, peaks = directory / "fragments.tsv.gz", directory / "peaks.bed"
    truncate_bgzf(prefix, fragments)
    barcodes, features, query, counts, rows, support, digest = expected_fragments(fragments, peaks)
    cache, matrix = directory / "sample.katac", directory / "matrix"
    measurements = {label: [] for label in ("validate_bgzf", "import_katac", "region_query_cli", "insertion_matrix_mex")}

    snap_cache = directory / "snapatac.h5ad"
    snap_matrix = directory / "snap-mex"
    snap_script = Path(__file__).with_name("snapatac_reference.py").resolve()
    if snapatac:
        measurements.update(snapatac_import=[], snapatac_insertion_matrix_mex=[])

    def measure(label, executable, *arguments):
        trial, output = timed([executable, *arguments], directory)
        measurements[label].append(trial)
        return output

    for _ in range(repetitions):
        cache.unlink(missing_ok=True)
        if matrix.exists():
            shutil.rmtree(matrix)
        observed = measure("validate_bgzf", binary, "validate", "--input", fragments)
        require(observed == tsv(("valid fragment rows", rows)), "Public fragment count differs")
        measure("import_katac", binary, "import-fragments", "--input", fragments, "--output", cache,
                "--sample", "atac_pbmc_500_nextgem", "--library", "library", "--reference", "GRCh38-2020-A",
                "--coordinates", "tn5-adjusted")
        observed = measure("region_query_cli", binary, "query", "--input", cache, "--output", "-",
                           "--contig", REGION[0], "--start", REGION[1], "--end", REGION[2])
        require(Counter(observed.splitlines(keepends=True)) == query, "Public region query differs")
        measure("insertion_matrix_mex", binary, "matrix", "--input", cache, "--type", "peaks", "--features",
                peaks, "--counting", "insertion", "--out", matrix)
        verify_matrix(matrix, barcodes, features, counts)
        if snapatac:
            snap_cache.unlink(missing_ok=True)
            if snap_matrix.exists():
                shutil.rmtree(snap_matrix)
            measure("snapatac_import", sys.executable, snap_script, "import", snap_cache, fragments, directory)
            measure("snapatac_insertion_matrix_mex", sys.executable, snap_script, "matrix", snap_cache, peaks, snap_matrix)
            verify_matrix(snap_matrix, barcodes, features, counts)

    return {
        "dataset": "atac_pbmc_500_nextgem",
        "source_url": SOURCE,
        "source_license": "CC BY 4.0",
        "producer": "Cell Ranger ATAC 2.0.0",
        "reference": "GRCh38-2020-A",
        "producer_called_nuclei": 484,
        "expected_source_bytes": 110797499,
        "source_prefix_bytes": prefix.stat().st_size,
        "source_prefix_sha256": sha256_file(prefix),
        "retained_bgzf_bytes": fragments.stat().st_size,
        "retained_bgzf_sha256": sha256_file(fragments),
        "decompressed_sha256": digest,
        "fragment_rows": rows,
        "supporting_pairs": support,
        "observed_barcodes": len(barcodes),
        "feature_count": len(features),
        "named_insertion_entries": len(counts),
        "region_query_rows": query.total(),
        "cache_bytes": cache.stat().st_size,
        "matrix_bytes": sum(path.stat().st_size for path in matrix.iterdir()),
        "binary_sha256": sha256_file(binary),
        "version": subprocess.check_output([binary, "--version"], text=True).strip(),
        "snapatac_version": "2.10.0" if snapatac else None,
        "snapatac_cache_bytes": snap_cache.stat().st_size if snapatac else None,
        "snapatac_matrix_bytes": sum(path.stat().st_size for path in snap_matrix.iterdir()) if snapatac else None,
        "measurements": {
            label: {
                "trials": trials,
                "median_wall_ns": statistics.median(trial["wall_ns"] for trial in trials),
                "median_peak_rss_kib": statistics.median(trial["peak_rss_kib"] for trial in trials),
            } for label, trials in measurements.items()
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--scratch", type=Path, default=Path("."))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--snapatac", action="store_true", help="also run installed SnapATAC2 2.10.0")
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("repeats must be positive")
    with tempfile.TemporaryDirectory(prefix="kira-atac-public-", dir=args.scratch.resolve()) as directory:
        result = run(args.binary.resolve(strict=True), args.prefix, Path(directory), args.repeats, args.snapatac)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="ascii")


if __name__ == "__main__":
    main()
