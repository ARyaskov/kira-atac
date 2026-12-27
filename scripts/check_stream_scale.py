"""Measure validation on an exact, streamed fragment count without input staging."""

import argparse
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time


def measure(binary, rows):
    # Vary coordinates and support over a bounded block with repeated barcodes.
    block = [f"chr1\t{i}\t{i+50}\tcell{i%512}\t{1+i%3}\n".encode() for i in range(32768)]
    copies, tail = divmod(rows, len(block))
    data = b"".join(block)
    start = time.monotonic()
    with subprocess.Popen([binary, "validate", "--input", "-"], stdin=subprocess.PIPE,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT) as proc:
        for _ in range(copies):
            proc.stdin.write(data)
        out, _ = proc.communicate(b"".join(block[:tail]))
        if proc.returncode or out.strip() != f"valid fragment rows\t{rows}".encode():
            raise RuntimeError(out.decode(errors="replace"))
    elapsed = time.monotonic() - start
    raw = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return dict(rows=rows, seconds=elapsed, rows_per_second=rows / elapsed,
                peak_rss_bytes=raw if sys.platform == "darwin" else raw * 1024,
                platform=os.uname().sysname, architecture=os.uname().machine)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--rows", type=int, default=100_000_000)
    args = parser.parse_args()
    if args.rows < 1:
        parser.error("expected positive row count")
    print(json.dumps(measure(args.binary.resolve(), args.rows)))
