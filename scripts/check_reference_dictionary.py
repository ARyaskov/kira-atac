"""Check locked FASTA references against independent SAM dictionaries."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from check_locked_reference import fixture
from check_portable_reference import run


def check(root, kira_bam):
    source, lock, key, _ = fixture(root)
    fasta = root / "reference.fa"
    fasta.write_bytes(gzip.decompress((source / "genome.fa.gz").read_bytes()))
    reference = root / "reference.dict"
    if kira_bam is None:
        reference.write_text(
            "@HD\tVN:1.6\tSO:unsorted\n"
            "@SQ\tSN:chr2\tLN:4\tM5:a1492afabde918a47da2a2c5b1dba15c\n"
            "@SQ\tSN:chr1\tLN:8\tM5:b877749449cf100f0fd2792d74eb55c6\n"
        )
    else:
        run(root, [kira_bam, "dict", fasta, "-o", reference])
        print("Read a SAM sequence dictionary produced by kira-bam dict.")
    output = root / "verified"
    preparer = Path(__file__).with_name("prepare_locked_reference.py")
    command = [sys.executable, preparer, lock, key, output, "--sequence-dictionary", reference]
    run(root, command)
    manifest = json.loads((output / "reference_lock.json").read_text())
    assert manifest["sam_dictionary_sha256"] == hashlib.sha256(reference.read_bytes()).hexdigest()

    # Keep the order-independent names and lengths; exchange only the M5 tags.
    header, left, right = reference.read_text().splitlines()
    prefix_l, m5_l = left.split("\tM5:", 1)
    prefix_r, m5_r = right.split("\tM5:", 1)
    reference.write_text(f"{header}\n{prefix_l}\tM5:{m5_r}\n{prefix_r}\tM5:{m5_l}\n")
    command[4] = root / "wrong"
    run(root, command, reject="Sequence dictionary M5 differs from FASTA")
    assert not command[4].exists()

    # Reordering complete records is allowed, while omitting a contig is an error.
    reference.write_text(f"{header}\n{right}\n{left}\n")
    run(root, command)
    assert (root / "wrong" / "genome.sizes").read_bytes() == (output / "genome.sizes").read_bytes()
    reference.write_text(f"{header}\n{left}\n")
    command[4] = root / "missing"
    run(root, command, reject="Sequence dictionary is missing FASTA contigs")
    assert not command[4].exists()
    print("Exact and reordered dictionaries pass. Swapped digests and missing contigs fail.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kira-bam", type=Path, help="Generate the reference with kira-bam dict")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        check(Path(directory), args.kira_bam.resolve(strict=True) if args.kira_bam else None)
