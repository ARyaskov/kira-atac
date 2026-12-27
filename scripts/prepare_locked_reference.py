"""Prepare a verified kira-bm Ensembl reference bundle for kira-atac."""

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def directory_digest(source, snapshots):
    """Use the kira-bm schema-1 directory digest over sorted relative paths."""
    records = []
    for root, _dirs, filenames in os.walk(source, followlinks=False):
        for name in filenames:
            path = Path(root) / name
            if path.is_symlink() or not path.is_file():
                continue
            if name == "metadata.json" or name.startswith(".kira-"):
                continue
            key = path.relative_to(source).as_posix()
            records.append((key, snapshots.get(key, path)))
    digest = hashlib.sha256()
    for key, path in sorted(records, key=lambda record: record[0].split("/")):
        digest.update(key.replace(chr(92), "/").encode())
        digest.update(b"\0")
        digest.update(sha256(path).encode("ascii"))
        digest.update(b"\n")
    return digest.hexdigest()


def fasta_lengths(path):
    lengths = {}
    name = None
    with gzip.open(path, "rt", encoding="ascii") as stream:
        for line in stream:
            line = line.rstrip()
            if line.startswith(">"):
                fields = line[1:].split()
                if not fields or fields[0] in lengths:
                    raise ValueError("Missing or repeated FASTA contig")
                name = fields[0]
                lengths[name] = 0
            elif line:
                if name is None or not re.fullmatch("[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+", line):
                    raise ValueError("Invalid genomic FASTA")
                lengths[name] += len(line)
    if not lengths or any(length == 0 for length in lengths.values()):
        raise ValueError("Empty FASTA sequence")
    return lengths


def genes_from_gtf(path, lengths, output):
    gene_ids = set()
    with gzip.open(path, "rt", encoding="utf-8") as stream, output.open("w") as out:
        for line in stream:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError("Expected nine GTF columns")
            seq, _, kind, start, end, _, strand, _, attributes = fields
            start, end = int(start), int(end)
            if not 1 <= start <= end <= lengths.get(seq, 0):
                raise ValueError(f"GTF interval is outside the FASTA dictionary for {seq}")
            if kind != "gene":
                continue
            match = re.search(r'(?:^|;\s*)gene_id "([^"\s]+)"', attributes)
            if match is None or strand not in ("+", "-") or match[1] in gene_ids:
                raise ValueError("Invalid or repeated stranded GTF gene")
            gene_ids.add(match[1])
            out.write(f"{seq}\t{start - 1}\t{end}\t{match[1]}\t0\t{strand}\n")
    if not gene_ids:
        raise ValueError("GTF has no gene rows")
    return len(gene_ids)


def portable_directory(lock, resolved_path):
    """Resolve the artifact layout produced by kira-bm bundle export."""
    parts = resolved_path.split("/")
    if (parts[:2] != [".kira-bm", "ensembl"] or len(parts) < 3
            or any(not part or part.startswith(".") or "\\" in part or ":" in part
                   for part in parts[1:])):
        raise ValueError("Invalid Ensembl path in the portable bundle lock")
    source = lock.parent
    for part in ("artifacts", *parts[1:]):
        source /= part
        if source.is_symlink():
            raise ValueError("Symbolic link in the portable bundle path")
    return source


def prepare(lock, entry_key, output, portable=False):
    data = json.loads(lock.read_text(encoding="utf-8"))
    if data.get("schema_version") != 1:
        raise ValueError("Unsupported kira-bm lock schema")
    entry = data.get("entries", {}).get(entry_key, {})
    key = f"{entry.get('dataset_type')}:{entry.get('id')}"
    if entry.get("format") is not None:
        key += f":{entry['format']}"
    if (entry_key != key or entry.get("dataset_type") != "ensembl"
            or entry.get("kind") != "directory" or entry.get("algorithm") != "sha256"):
        raise ValueError("Expected a locked Ensembl directory with a SHA-256 digest")
    if portable:
        source = portable_directory(lock, entry["resolved_path"])
    else:
        source = (lock.parent / entry["resolved_path"]).resolve(strict=True)
    required = ("genome.fa.gz", "annotation.gtf.gz")
    if not source.is_dir() or any(
        not (source / name).is_file() or (source / name).is_symlink() for name in required
    ):
        raise ValueError("Required Ensembl FASTA or GTF is absent")
    with TemporaryDirectory(dir=output.parent) as directory:
        stage = Path(directory)
        snapshots = {name: stage / name for name in required}
        for name, dest in snapshots.items():
            shutil.copyfile(source / name, dest)
        if directory_digest(source, snapshots) != entry["digest"]:
            raise ValueError("Ensembl bundle SHA-256 differs from the kira-bm lock")
        lengths = fasta_lengths(snapshots["genome.fa.gz"])
        count = genes_from_gtf(snapshots["annotation.gtf.gz"], lengths, stage / "genes.bed")
        (stage / "genome.sizes").write_text("".join(
            f"{name}\t{lengths[name]}\n" for name in sorted(lengths)
        ), encoding="utf-8")
        manifest = {
            "schema_version": 1,
            "kira_bm_entry": entry_key,
            "kira_bm_bundle_sha256": entry["digest"],
            "release": entry.get("release"),
            "assembly": (entry.get("options") or {}).get("assembly"),
            "gene_count": count,
            "contig_count": len(lengths),
            "files_sha256": {item.name: sha256(item) for item in stage.iterdir()},
        }
        (stage / "reference_lock.json").write_text(
            json.dumps(manifest, sort_keys=True, indent=2) + "\n", encoding="utf-8"
        )
        output.mkdir()
        published = []
        try:
            for path in stage.iterdir():
                if path.name != "reference_lock.json":
                    os.link(path, output / path.name)
                    published.append(output / path.name)
            os.link(stage / "reference_lock.json", output / "reference_lock.json")
        except OSError:
            for path in published:
                path.unlink()
            output.rmdir()
            raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lock", type=Path)
    parser.add_argument("entry", help="Ensembl lock entry key")
    parser.add_argument("output", type=Path)
    parser.add_argument("--portable-bundle", action="store_true",
                        help="Read payload files from a kira-bm bundle export's artifacts directory")
    args = parser.parse_args()
    try:
        prepare(args.lock, args.entry, args.output, portable=args.portable_bundle)
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
