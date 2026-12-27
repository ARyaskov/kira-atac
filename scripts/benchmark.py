#!/usr/bin/env python3
"""Benchmark the release CLI against independent synthetic fragment and MEX oracles."""

import argparse
from collections import Counter, defaultdict
import ctypes
import gzip
import hashlib
import json
import math
import mmap
import os
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import sys
import tempfile
import time


CONTIGS = ("chr1", "chr2", "chrM")
REGION = ("chr1", 0, 500)
FEATURE_STRIDE = 1024
FEATURE_WIDTH = 512


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def barcode(index):
    bases = "ACGT"
    return "".join(bases[(index >> bit) & 3] for bit in range(30, -1, -2)) + "-1"


def row(index, barcodes):
    contig = "chrM" if index % 59 == 0 else CONTIGS[index % 2]
    start = index // 128 * 1230 + index % 128 * 3
    end = start + 40 + index * 137 % 330
    support = 1 + index % 7 if index % 17 == 0 else 1
    return contig, start, end, barcodes[index % len(barcodes)], support


def tsv(record):
    return ("\t".join(map(str, record)) + "\n").encode("ascii")


def sha256_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def generate(args, directory):
    barcodes = [barcode(index) for index in range(args.cells)]
    first = directory / "fragments.tsv"
    stride = 65537
    while math.gcd(stride, args.fragments) != 1:
        stride += 1
    query_barcode = barcodes[len(barcodes) // 3]
    with first.open("wb") as stream:
        for position in range(args.fragments):
            stream.write(tsv(row((position * stride) % args.fragments, barcodes)))
    second = directory / "fragments.tsv.gz"
    with first.open("rb") as source, second.open("wb") as target:
        with gzip.GzipFile(fileobj=target, mode="wb", filename="", mtime=0) as compressed:
            shutil.copyfileobj(source, compressed)

    peaks = directory / "peaks.bed"
    feature_ids = []
    with peaks.open("wb") as stream:
        for index in range(args.features):
            start = index * FEATURE_STRIDE
            end = start + FEATURE_WIDTH
            feature_id = f"chr1:{start}-{end}"
            feature_ids.append(feature_id)
            stream.write(tsv(("chr1", start, end, feature_id)))

    ordered = hashlib.sha256()
    query_oracles = {"region": bytearray(), "barcode": bytearray()}
    matrix_oracle = Counter()
    for chrom in CONTIGS:
        for index in range(args.fragments):
            record = row(index, barcodes)
            contig, start, end, cell, _ = record
            if contig != chrom:
                continue
            line = tsv(record)
            ordered.update(line)
            if contig == REGION[0] and start < REGION[2] and end > REGION[1]:
                query_oracles["region"].extend(line)
            if cell == query_barcode:
                query_oracles["barcode"].extend(line)
            if contig == "chr1":
                for insertion in (start, end - 1):
                    feature_index, within_stride = divmod(insertion, FEATURE_STRIDE)
                    if feature_index < args.features and within_stride < FEATURE_WIDTH:
                        matrix_oracle[(feature_ids[feature_index], cell)] += 1
    return first, second, peaks, barcodes, feature_ids, query_barcode, query_oracles, matrix_oracle, ordered.hexdigest()


def verify_matrix(directory, barcodes, feature_ids, oracle):
    with gzip.open(directory / "features.tsv.gz", "rt", encoding="ascii") as stream:
        features = [line.rstrip("\n").split("\t") for line in stream]
    with gzip.open(directory / "barcodes.tsv.gz", "rt", encoding="ascii") as stream:
        cells = [line.rstrip("\n") for line in stream]
    require(features == [[feature, feature, "Peaks"] for feature in feature_ids], "MEX features differ")
    require(cells == barcodes, "MEX barcodes differ")
    with gzip.open(directory / "matrix.mtx.gz", "rt", encoding="ascii") as stream:
        header = next(stream).strip()
        require(header == "%%MatrixMarket matrix coordinate integer general", "Unexpected matrix header")
        shape = tuple(map(int, next(stream).split()))
        require(shape == (len(feature_ids), len(barcodes), len(oracle)), "MEX shape differs")
        observed = {}
        for line in stream:
            feature, cell, count = map(int, line.split())
            require(1 <= feature <= len(features) and 1 <= cell <= len(cells), "Invalid MEX index")
            key = (features[feature - 1][0], cells[cell - 1])
            require(key not in observed, "Duplicate MEX entry")
            observed[key] = count
    require(observed == oracle, "Named MEX counts differ")


def cache_residency(path):
    """Observe source pages currently resident on the Linux benchmark host."""
    page_size = os.sysconf("SC_PAGE_SIZE")
    size = path.stat().st_size
    pages = math.ceil(size / page_size)
    residency = (ctypes.c_ubyte * pages)()
    with path.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_COPY) as mapping:
        address = ctypes.addressof(ctypes.c_ubyte.from_buffer(mapping))
        if ctypes.CDLL(None, use_errno=True).mincore(ctypes.c_void_p(address), ctypes.c_size_t(size), residency):
            error = ctypes.get_errno()
            raise OSError(error, os.strerror(error))
    return {"resident_pages": sum(bool(value & 1) for value in residency), "pages": pages}


def warm_cache(path):
    with path.open("rb") as stream:
        while stream.read(1024 * 1024):
            pass


def advise_cold(path):
    with path.open("rb") as stream:
        os.posix_fadvise(stream.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)
    return cache_residency(path)


def timed(command, directory, output=None):
    timer = directory / "gnu-time.tsv"
    env = os.environ.copy()
    env["TMPDIR"] = str(directory)
    env["LC_ALL"] = "C"
    status = ["/usr/bin/time", "-f", "%U\t%S\t%M", "-o", str(timer), "--", *map(str, command)]
    started = time.perf_counter_ns()
    if output is None:
        stdout = subprocess.run(status, check=True, env=env, stdout=subprocess.PIPE).stdout
    else:
        with output.open("wb") as writer:
            subprocess.run(status, check=True, env=env, stdout=writer)
        stdout = None
    wall_ns = time.perf_counter_ns() - started
    user, system, rss = timer.read_text(encoding="ascii").strip().split("\t")
    return {
        "wall_ns": wall_ns,
        "user_seconds": float(user),
        "system_seconds": float(system),
        "peak_rss_kib": int(rss),
    }, stdout


def measure(args, directory):
    plain, compressed, peaks, barcodes, feature_ids, query_barcode, queries, matrix_reference, export_digest = generate(
        args, directory
    )
    cache = directory / "fragments.katac"
    export = directory / "exported.tsv"
    matrix = directory / "mex"
    pipeline = directory / "pipeline" if args.pipeline_only else None
    if pipeline is not None:
        cache, matrix = pipeline / "fragments.katac", pipeline / "matrix"
        sizes = directory / "genome.sizes"
        contig_length = max((args.fragments // 128 + 1) * 1230 + 1024, args.features * FEATURE_STRIDE)
        sizes.write_bytes(b"".join(tsv((contig, contig_length)) for contig in CONTIGS))
        expected_support = sum(row(index, barcodes)[4] for index in range(args.fragments))
    trials = defaultdict(list)
    cache_bytes = None
    matrix_bytes = None

    def run(label, flags, output=None, residency=None):
        measurement, stdout = timed([args.binary, *flags], directory, output)
        if residency is not None:
            measurement.update(residency)
        trials[label].append(measurement)
        return stdout

    for repetition in range(args.repeats):
        print(f"Measuring repetition {repetition + 1} of {args.repeats}", file=sys.stderr)
        if pipeline is not None:
            if pipeline.exists():
                shutil.rmtree(pipeline)
            run("pipeline_import_qc_matrix", [
                "run", "--fragments", plain, "--sample", "sample", "--library", "library",
                "--reference", "synthetic", "--coordinates", "tn5-adjusted", "--sizes", sizes,
                "--peaks", peaks, "--counting", "insertion", "--out", pipeline,
            ])
            verify_matrix(matrix, barcodes, feature_ids, matrix_reference)
            summary = json.loads((pipeline / "qc" / "summary.json").read_text())
            require(summary == {
                "observed_barcodes": args.cells, "fragment_rows": args.fragments,
                "supporting_pairs": expected_support, "coordinate_state": "tn5-adjusted",
            }, "Pipeline QC sample totals differ")
            cache_bytes = cache.stat().st_size
            matrix_bytes = sum(path.stat().st_size for path in matrix.iterdir())
            continue
        for label, fixture in [("validate_tsv", plain), ("validate_gzip", compressed)]:
            observed = run(label, ["validate", "--input", fixture])
            require(observed == tsv(("valid fragment rows", args.fragments)), f"{label} row count differs")

        cache.unlink(missing_ok=True)
        run("import_katac", [
            "import-fragments", "--input", plain, "--output", cache, "--sample", "sample",
            "--library", "library", "--reference", "synthetic", "--coordinates", "tn5-adjusted",
        ])
        cache_bytes = cache.stat().st_size
        inspect = ["inspect", "--input", cache]
        expected = b"".join(tsv(item) for item in [
            ("sample", "sample"), ("library", "library"), ("reference", "synthetic"),
            ("coordinates", "tn5-adjusted"), ("fragment_rows", args.fragments),
        ])
        observed = run("first_reopen", inspect, residency=cache_residency(cache))
        require(observed == expected, "KATAC first reopen metadata differs")
        resident = advise_cold(cache)
        observed = run("advised_cold_reopen", inspect, residency=resident)
        require(observed == expected, "KATAC advised-cold reopen metadata differs")
        warm_cache(cache)
        observed = run("warm_reopen", inspect, residency=cache_residency(cache))
        require(observed == expected, "KATAC warm reopen metadata differs")

        region_flags = ["--contig", REGION[0], "--start", REGION[1], "--end", REGION[2]]
        for label, flags in [("region", region_flags), ("barcode", ["--barcode", query_barcode])]:
            observed = run(f"{label}_query_cli", ["query", "--input", cache, "--output", "-", *flags])
            require(observed == queries[label], f"KATAC {label} query differs")

        run("export_all", ["export-fragments", "--input", cache, "--output", "-"], output=export)
        require(sha256_file(export) == export_digest, "KATAC export SHA-256 differs")

        if matrix.exists():
            shutil.rmtree(matrix)
        run("insertion_matrix_mex", [
            "matrix", "--input", cache, "--out", matrix, "--type", "peaks", "--features", peaks,
            "--counting", "insertion", "--format", "10x",
        ])
        verify_matrix(matrix, barcodes, feature_ids, matrix_reference)
        matrix_bytes = sum(path.stat().st_size for path in matrix.iterdir())

        if args.query_binary is not None:
            timing, output = timed([
                args.query_binary, cache, *REGION, query_barcode, args.query_repeats,
            ], directory)
            trials["in_process_example_total"].append(timing)
            samples = dict((label, (int(ns), int(count))) for label, ns, count in (
                line.split("\t") for line in output.decode("ascii").splitlines()
            ))
            require(set(samples) == {"open", "region", "barcode"}, "In-process timings differ")
            for label, expected_rows in [
                ("open", args.fragments), ("region", queries["region"].count(b"\n") * args.query_repeats),
                ("barcode", queries["barcode"].count(b"\n") * args.query_repeats),
            ]:
                elapsed_ns, rows = samples[label]
                require(rows == expected_rows, f"In-process {label} total differs")
                trials[f"in_process_{label}"].append({"wall_ns": elapsed_ns, "rows": rows})

    temporary_bytes = {
        "cache_staging_payload": cache_bytes,
        "per_safe_snapshot_payload": cache_bytes,
        "matrix_staging_payload": matrix_bytes,
        "peak_allocated_disk_bytes": None,
    }
    if pipeline is not None:
        temporary_bytes["pipeline_output_payload"] = sum(
            path.stat().st_size for path in pipeline.rglob("*") if path.is_file()
        )
    fixture = {
        "name": "synthetic-clustered-v1",
        "cell_count": args.cells,
        "fragment_count": args.fragments,
        "feature_count": args.features,
        "plain_tsv_bytes": plain.stat().st_size,
        "plain_tsv_sha256": sha256_file(plain),
        "gzip_tsv_bytes": compressed.stat().st_size,
        "gzip_tsv_sha256": sha256_file(compressed),
        "cache_bytes": cache_bytes,
        "cache_sha256": sha256_file(cache),
        "mex_bytes": matrix_bytes,
        "mex_nonzeros": len(matrix_reference),
        "region_query_rows": queries["region"].count(b"\n"),
        "barcode_query_rows": queries["barcode"].count(b"\n"),
    }
    return fixture, trials, temporary_bytes


def command_output(*command):
    return subprocess.check_output(command, text=True).strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=Path("target/release/kira-atac"))
    parser.add_argument("--query-binary", type=Path)
    parser.add_argument("--scratch", type=Path, default=Path("."))
    parser.add_argument("--pipeline-only", action="store_true",
                        help="measure single-command import, QC and matrix construction")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--fragments", type=int, default=1_000_000)
    parser.add_argument("--cells", type=int, default=1_000)
    parser.add_argument("--features", type=int, default=5_000)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--query-repeats", type=int, default=10_000)
    args = parser.parse_args()
    if sys.platform != "linux" or not Path("/usr/bin/time").is_file():
        parser.error("Linux and /usr/bin/time (GNU Time) are required")
    if not 0 < args.cells <= min(args.fragments, 2**32):
        parser.error("cell count must be positive and fit the synthetic barcode space and row count")
    if min(args.fragments, args.features, args.repeats, args.query_repeats) <= 0:
        parser.error("fragment, feature and repeat counts must be positive")
    args.binary = args.binary.resolve(strict=True)
    if args.query_binary is not None:
        if args.pipeline_only:
            parser.error("--pipeline-only and --query-binary are mutually exclusive")
        args.query_binary = args.query_binary.resolve(strict=True)
    args.scratch = args.scratch.resolve(strict=True)

    with tempfile.TemporaryDirectory(prefix="kira-atac-benchmark-", dir=args.scratch) as path:
        fixture, trials, temporary_bytes = measure(args, Path(path))
    cpu = next(line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
               if line.startswith(("model name", "Hardware")))
    memory_kib = int(Path("/proc/meminfo").read_text().splitlines()[0].split()[1])
    simd = next((line.split(":", 1)[1].split() for line in Path("/proc/cpuinfo").read_text().splitlines()
                 if line.startswith(("flags", "Features"))), [])
    report = {
        "benchmark_schema": 1,
        "dataset": fixture,
        "host": {
            "cpu": cpu,
            "architecture": platform.machine(),
            "os_kernel": platform.release(),
            "online_logical_cpus": os.cpu_count(),
            "kernel_reported_memory_kib": memory_kib,
            "filesystem": command_output("findmnt", "-T", str(args.scratch), "-o", "FSTYPE", "-n"),
            "simd_backend": "AVX2" if "avx2" in simd else "NEON" if "asimd" in simd else None,
            "workload_threads": 1,
        },
        "build": {
            "version": command_output(str(args.binary), "--version"),
            "binary_sha256": sha256_file(args.binary),
            "query_binary_sha256": sha256_file(args.query_binary) if args.query_binary is not None else None,
            "git_head_at_measurement": command_output("git", "rev-parse", "HEAD"),
            "working_tree_had_changes": bool(command_output("git", "status", "--porcelain")),
        },
        "temporary_storage": temporary_bytes,
        "query_repeats_per_batch": args.query_repeats if args.query_binary is not None else None,
        "comparators": [],
        "correctness": "All outputs passed independent Python oracles outside timed regions.",
        "measurements": {
            label: {
                "trials": samples,
                "median_wall_ns": statistics.median(item["wall_ns"] for item in samples),
                "median_peak_rss_kib": statistics.median(item["peak_rss_kib"] for item in samples)
                if "peak_rss_kib" in samples[0] else None,
            } for label, samples in trials.items()
        },
    }
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="ascii")


if __name__ == "__main__":
    main()
