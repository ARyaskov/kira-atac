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


def scan_fasta(path, hash_sequences):
    lengths = {}
    hashes = {}
    name = None
    digest = None
    with gzip.open(path, "rt", encoding="ascii") as stream:
        for line in stream:
            line = line.rstrip()
            if line.startswith(">"):
                if digest is not None:
                    hashes[name] = digest.hexdigest()
                fields = line[1:].split()
                if not fields or fields[0] in lengths:
                    raise ValueError("Missing or repeated FASTA contig")
                name = fields[0]
                lengths[name] = 0
                if hash_sequences:
                    digest = hashlib.md5(usedforsecurity=False)
            elif line:
                if name is None or not re.fullmatch("[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+", line):
                    raise ValueError("Invalid genomic FASTA")
                lengths[name] += len(line)
                if digest is not None:
                    digest.update(line.upper().encode("ascii"))
    if digest is not None:
        hashes[name] = digest.hexdigest()
    if not lengths or any(length == 0 for length in lengths.values()):
        raise ValueError("Empty FASTA sequence")
    return lengths, hashes


def verify_sam_dictionary(data, lengths, sequence_hashes):
    found = set()
    for line in data.decode("utf-8").splitlines():
        fields = line.split("\t")
        if fields[0] != "@SQ":
            continue
        tags = {}
        for field in fields[1:]:
            key, separator, value = field.partition(":")
            if not separator or key in tags:
                raise ValueError("Invalid SAM sequence dictionary record")
            tags[key] = value
        name = tags.get("SN")
        size = tags.get("LN", "")
        m5 = tags.get("M5", "").lower()
        if name not in lengths or name in found:
            raise ValueError(f"Unknown or repeated contig in sequence dictionary: {name}")
        if not (size.isascii() and size.isdecimal() and int(size) == lengths[name]):
            raise ValueError(f"Sequence dictionary length differs from FASTA for {name}")
        if m5 != sequence_hashes[name]:
            raise ValueError(f"Sequence dictionary M5 differs from FASTA for {name}")
        found.add(name)
    if found != lengths.keys():
        raise ValueError("Sequence dictionary is missing FASTA contigs")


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


def prepare(lock, entry_key, output, portable=False, sequence_dictionary=None):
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
        lengths, sequence_hashes = scan_fasta(
            snapshots["genome.fa.gz"], hash_sequences=sequence_dictionary is not None
        )
        if sequence_dictionary is not None:
            dictionary_bytes = sequence_dictionary.read_bytes()
            verify_sam_dictionary(dictionary_bytes, lengths, sequence_hashes)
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
        if sequence_dictionary is not None:
            manifest["sam_dictionary_sha256"] = hashlib.sha256(dictionary_bytes).hexdigest()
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
    parser.add_argument("--sequence-dictionary", type=Path, metavar="DICT",
                        help="Require matching SAM sequence names, lengths and M5 digests")
    args = parser.parse_args()
    try:
        prepare(args.lock, args.entry, args.output, portable=args.portable_bundle,
                sequence_dictionary=args.sequence_dictionary)
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
