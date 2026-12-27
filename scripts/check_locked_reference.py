"""Exercise Ensembl lock validation and the public kira-atac reference contract."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory


def fixture(root):
    source = root / ".kira-bm" / "ensembl"
    source.mkdir(parents=True)
    (source / "genome.fa.gz").write_bytes(gzip.compress(b">chr2\nAAac\n>chr1\nACT\nGGCAA\n"))
    (source / "annotation.gtf.gz").write_bytes(gzip.compress(
        b'##fixture\nchr1\tfixture\tgene\t2\t6\t.\t-\t.\tgene_id "gene-a";\n'
        b'chr2\tfixture\tgene\t1\t4\t.\t+\t.\tgene_id "gene-b";\n'
    ))
    (source / "metadata.json").write_text('{"volatile":"ignored"}')
    key = "ensembl:fixture@116"
    lock = root / "kira-bm.lock"

    def write_lock():
        # Independently construct the published schema-1 digest. The fixture
        # contains exactly two payload files with explicitly ordered names.
        names = ("annotation.gtf.gz", "genome.fa.gz")
        records = [
            name.encode("ascii") + b"\0"
            + hashlib.sha256((source / name).read_bytes()).hexdigest().encode("ascii")
            + b"\n"
            for name in names
        ]
        lock.write_text(json.dumps({
            "schema_version": 1,
            "generator": "kira-bm/0.4.0",
            "entries": {key: {
                "dataset_type": "ensembl", "id": "fixture@116", "source": "ensembl",
                "release": "116", "kind": "directory", "algorithm": "sha256",
                "digest": hashlib.sha256(b"".join(records)).hexdigest(),
                "resolved_path": ".kira-bm/ensembl",
                "recorded_at": "2026-01-01T00:00:00Z",
                "options": {"assembly": "fixture-v1"},
            }},
        }))

    write_lock()
    return source, lock, key, write_lock


def verify(root, binary):
    source, lock, key, write_lock = fixture(root)
    preparer = Path(__file__).with_name("prepare_locked_reference.py")

    def call(command, *args, reject=None):
        process = subprocess.run([command, *args], text=True, capture_output=True, cwd=root)
        if reject is not None:
            assert process.returncode != 0 and reject in process.stderr, process.stderr
        else:
            assert process.returncode == 0, process.stderr
        return process.stdout

    call(sys.executable, preparer, lock, key, "verified")
    verified = root / "verified"
    assert (verified / "genes.bed").read_text() == (
        "chr1\t1\t6\tgene-a\t0\t-\nchr2\t0\t4\tgene-b\t0\t+\n"
    )
    assert (verified / "genome.sizes").read_text() == "chr1\t8\nchr2\t4\n"
    (root / "fragments.tsv").write_text("chr1\t1\t6\tX\t1\nchr2\t0\t3\tY\t1\n")
    common = ["--input", "fragments.tsv", "--sample", "s", "--library", "l",
              "--reference", "fixture-v1", "--coordinates", "tn5-adjusted"]
    call(binary, "import-fragments", *common, "--out", "cache", "--sizes", "verified/genome.sizes",
         "--reference-fasta", "verified/genome.fa.gz")
    inspect = dict(row.split("\t", 1) for row in call(binary, "inspect", "--input", "cache").splitlines())
    sizes = hashlib.sha256(b"chr1\0" + struct.pack("<Q", 8) + b"chr2\0" + struct.pack("<Q", 4))
    sequences = hashlib.sha256(
        b"chr1\0" + hashlib.sha256(b"ACTGGCAA").digest()
        + b"chr2\0" + hashlib.sha256(b"AAAC").digest()
    )
    assert inspect["sizes_sha256"] == sizes.hexdigest()
    assert inspect["sequence_sha256"] == sequences.hexdigest()
    call(binary, "gene-activity", "--input", "cache", "--sizes", "verified/genome.sizes",
         "--genes", "verified/genes.bed", "--region", "gene-body", "--out", "activity")
    observed = (root / "activity" / "activity.mtx").read_text().splitlines()
    assert observed[1:] == ["2 2 2", "1 1 1", "2 2 1"], observed

    # Change one base without changing the chromosome length or assembly name.
    fasta = source / "genome.fa.gz"
    fasta.write_bytes(gzip.compress(b">chr2\nAAac\n>chr1\nACTG\nGTAA\n"))
    call(sys.executable, preparer, lock, key, "stale", reject="differs from the kira-bm lock")
    assert not (root / "stale").exists()
    write_lock()
    call(sys.executable, preparer, lock, key, "changed")
    call(binary, "import-fragments", *common, "--out", "other", "--sizes", "changed/genome.sizes",
         "--reference-fasta", "changed/genome.fa.gz")
    for cache in ("cache", "other"):
        call(binary, "matrix", "--input", cache, "--type", "peaks", "--features",
             "verified/genes.bed", "--out", f"matrix-{cache}")
    call(binary, "merge-matrices", "--input", "A=matrix-cache", "--input", "B=matrix-other",
         "--out", "merged", reject="incompatible reference")
    assert not (root / "merged").exists()

    # Refreshing the lock does not make an out-of-range annotation valid.
    (source / "annotation.gtf.gz").write_bytes(gzip.compress(
        b'chr1\tfixture\tgene\t2\t9\t.\t-\t.\tgene_id "bad";\n'
    ))
    write_lock()
    call(sys.executable, preparer, lock, key, "invalid", reject="outside the FASTA dictionary")
    assert not (root / "invalid").exists()
    print("Verified locked FASTA and GTF, exact activity and assembly digests, and both negative controls.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        verify(Path(directory), args.binary.resolve(strict=True))
