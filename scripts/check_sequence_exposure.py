#!/usr/bin/env python3
"""Check independent endpoint weights and neutral peak-call equivalence."""

import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def verify(binary, root):
    builder = Path(__file__).with_name("make_sequence_exposure.py")
    (root / "ref.fa").write_text(">c\nAACCNGTT\n")
    observed = root / "weights.tsv"
    for rates, expected in [
        (["1", "2", "3", "4"], "c\t0\t2\t1000\t4000\nc\t2\t4\t2000\t3000\n"
         "c\t4\t5\t1000\t1000\nc\t5\t6\t3000\t2000\nc\t6\t8\t4000\t1000\n"),
        (["1"] * 4, "c\t0\t8\t1000\t1000\n"),
    ]:
        (root / "rates").write_text("kmer\trelative_rate\n" +
            "".join(f"{base}\t{rate}\n" for base, rate in zip("ACGT", rates, strict=True)))
        with observed.open("w") as output:
            subprocess.run([sys.executable, builder, "ref.fa", "rates"], cwd=root,
                           stdout=output, check=True)
        assert observed.read_text() == expected
    (root / "sizes").write_text("c\t8\n")
    (root / "fragments").write_text("".join(f"c\t2\t4\ttarget{i}\t1\n" for i in range(100)))
    subprocess.run([binary, "import-fragments", "--input", "fragments", "--sample", "test",
                    "--library", "test", "--reference", "test", "--coordinates", "tn5-adjusted",
                    "--deduplication", "collapsed", "--sizes", "sizes", "--out", "test.katac"],
                   cwd=root, check=True)
    call = [binary, "call-peaks", "--input", "test.katac", "--sizes", "sizes", "--method", "local",
            "--bin-size", "2", "--background-radius", "2", "--min-insertions", "1"]
    subprocess.run([*call, "--out", "uniform.bed"], cwd=root, check=True)
    subprocess.run([*call, "--out", "weighted.bed", "--background-weights", observed],
                   cwd=root, check=True)
    expected = (root / "uniform.bed").read_bytes()
    assert expected and (root / "weighted.bed").read_bytes() == expected
    print("Oriented weights match fixed expectations and uniform weights preserve peak calls.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="atac-sequence-exposure-") as work:
        verify(args.binary.resolve(), Path(work))
