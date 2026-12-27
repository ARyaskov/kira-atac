"""Compare cut-weighted activity with paired RNA on a bounded Cell Ranger ARC interval."""

import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory

import numpy as np
from scipy.io import mmread
from scipy.stats import rankdata


def fragments(path, contig):
    """Yield complete rows from a contiguous prefix, stopping at the next contig."""
    found = False
    try:
        with gzip.open(path, "rt", encoding="ascii") as stream:
            for line in stream:
                if line.startswith("#"):
                    continue
                if not line.endswith("\n"):
                    break
                name, start, end, barcode, support, *_ = line.split()
                if name == contig:
                    found = True
                    yield int(start), int(end), barcode, int(support)
                elif found:
                    return
    except EOFError:
        # The input may be a compressed prefix ending within its final block.
        pass


def paired_rna(stream, depth, limit):
    barcodes = None
    features = None
    selected = None
    entries = defaultdict(list)
    with tarfile.open(fileobj=stream, mode="r|*") as archive:
        for item in archive:
            name = Path(item.name).name
            if name not in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"):
                continue
            with archive.extractfile(item) as raw, gzip.GzipFile(fileobj=raw) as block:
                if name == "barcodes.tsv.gz":
                    barcodes = [line.decode().strip() for line in block]
                    assert len(barcodes) == len(set(barcodes))
                    candidates = [
                        i for i, barcode in enumerate(barcodes, 1) if depth[barcode] >= 20
                    ]
                    selected = set(sorted(
                        candidates, key=lambda i: hashlib.sha256(barcodes[i - 1].encode()).digest()
                    )[:limit])
                elif name == "features.tsv.gz":
                    features = [line.decode().rstrip("\n").split("\t") for line in block]
                else:
                    if selected is None:
                        raise ValueError("Expected a barcode table before the ARC count matrix")
                    assert selected
                    assert block.readline() == b"%%MatrixMarket matrix coordinate integer general\n"
                    line = block.readline()
                    while line.startswith(b"%"):
                        line = block.readline()
                    row_count, column_count, expected_entries = map(int, line.split())
                    assert column_count == len(barcodes)
                    seen = 0
                    for line in block:
                        row, col, count = map(int, line.split())
                        if col in selected:
                            entries[col].append((row - 1, count))
                        seen += 1
                    assert seen == expected_entries
    assert features is not None and len(features) == row_count
    assert set(entries) == selected
    for column in entries.values():
        assert len({row for row, _ in column}) == len(column)
    return features, {barcodes[col - 1]: rows for col, rows in entries.items()}


def gene_models(gtf, contig, lo, hi, feature_rows):
    # GENCODE and ARC can differ in identifier version suffixes. Join on the
    # stable Ensembl identifier and require one row on both sides.
    rna = {}
    for row, (identifier, _name, modality, chromosome, *_rest) in enumerate(feature_rows):
        if modality == "Gene Expression" and chromosome == contig:
            key = identifier.split(".")[0]
            if key in rna:
                raise ValueError(f"Ambiguous RNA identifier {key}")
            rna[key] = row
    genes = {}
    with gzip.open(gtf, "rt") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chromosome, _, kind, start, end, _, strand, _, attributes = line.rstrip().split("\t")
            if chromosome != contig or kind != "gene":
                continue
            start, end = int(start) - 1, int(end)
            if start < lo or end > hi:
                continue
            identifier = re.search(r'gene_id "([^"]+)"', attributes)[1].split(".")[0]
            if identifier in rna:
                if identifier in genes:
                    raise ValueError(f"Ambiguous GTF identifier {identifier}")
                genes[identifier] = (start, end, strand, rna[identifier])
    assert genes
    return genes


def rank_columns(matrix):
    ranks = rankdata(matrix, axis=0)
    ranks -= ranks.mean(axis=0)
    norms = np.linalg.norm(ranks, axis=0)
    if not np.all(norms > 0):
        raise ValueError("Spearman correlation requires variation within every tested gene")
    ranks /= norms
    return ranks


def compare(root, args, archive):
    binary = args.binary.resolve()
    contig = args.contig
    # First observed start is a conservative lower locus bound. The last
    # complete row's start is an exclusive upper bound for retained genes.
    depth = Counter()
    lo = None
    hi = None
    for start, _end, barcode, _support in fragments(args.fragment_prefix, contig):
        if lo is None:
            lo = start
        if hi is not None and start < hi:
            raise ValueError("Expected coordinate-sorted fragments")
        hi = start
        depth[barcode] += 1
    assert lo is not None and hi > lo
    features, expression = paired_rna(archive, depth, args.cells)
    genes = gene_models(args.gtf, contig, lo, hi, features)
    cuts = defaultdict(list)
    with (root / "fragments.tsv").open("w") as stream:
        for start, end, barcode, support in fragments(args.fragment_prefix, contig):
            if barcode in expression:
                stream.write(f"{contig}\t{start}\t{end}\t{barcode}\t{support}\n")
                cuts[barcode].extend((start, end - 1))
    assert set(cuts) == set(expression)
    with (root / "genes.bed").open("w") as stream:
        for gene, (start, end, strand, _row) in genes.items():
            stream.write(f"{contig}\t{start}\t{end}\t{gene}\t0\t{strand}\n")
    # The matching chromosome length is supplied explicitly by the caller.
    (root / "sizes").write_text(f"{contig}\t{args.contig_length}\n")

    def run(*options):
        subprocess.run([binary, *options], cwd=root, check=True)

    run("import-fragments", "--input", "fragments.tsv", "--out", "arcsample",
        "--sample", "PBMC", "--library", "Multiome", "--reference", "GRCh38",
        "--sizes", "sizes", "--coordinates", "tn5-adjusted", "--deduplication", "collapsed")
    result = {}
    cells = sorted(cuts)
    rna = np.zeros((len(cells), len(genes)), dtype=np.float64)
    rows = {row: index for index, (_start, _end, _strand, row) in enumerate(genes.values())}
    for index, barcode in enumerate(cells):
        depth = 0
        for row, count in expression[barcode]:
            if features[row][2] == "Gene Expression":
                depth += count
                if row in rows:
                    rna[index, rows[row]] = count
        assert depth > 0
        rna[index, :] /= depth

    for label, decay in (("unweighted", None), ("decay", args.decay)):
        extra = ("--decay-bases", str(decay)) if decay is not None else ()
        run("gene-activity", "--input", "arcsample", "--sizes", "sizes", "--genes",
            "genes.bed", "--region", "gene-body", "--counting", "insertion",
            "--ambiguous-cuts", "all", "--out", label, *extra)
        dest = root / label
        assert (dest / "barcodes.tsv").read_text().splitlines() == cells
        labels = [row.split("\t")[3] for row in (dest / "gene_regions.bed").read_text().splitlines()]
        assert list(genes) == labels
        activity = mmread(dest / "activity.mtx", spmatrix=False).toarray().T
        oracle = np.zeros_like(activity)
        for index, barcode in enumerate(cells):
            positions = np.sort(cuts[barcode])
            for gene, (start, end, strand, _row) in enumerate(genes.values()):
                a, b = np.searchsorted(positions, [start, end])
                if decay is None:
                    oracle[index, gene] = b - a
                else:
                    anchor = start if strand == "+" else end - 1
                    oracle[index, gene] = np.exp(-np.abs(positions[a:b] - anchor) / decay).sum()
        np.testing.assert_allclose(activity, oracle, rtol=1e-12, atol=1e-12)
        activity /= np.array([len(cuts[barcode]) for barcode in cells])[:, None]
        measurable = (np.count_nonzero(activity, axis=0) >= 8) & (
            np.count_nonzero(rna, axis=0) >= 8)
        measurable &= (np.ptp(activity, axis=0) > 0) & (np.ptp(rna, axis=0) > 0)
        assert measurable.sum() >= 8
        left, right = rank_columns(activity[:, measurable]), rank_columns(rna[:, measurable])
        paired = float(np.median((left * right).sum(axis=0)))
        rng = np.random.default_rng(19)
        null = [float(np.median((left * right[rng.permutation(len(cells)), :]).sum(axis=0)))
                for _ in range(199)]
        result[label] = {
            "measurable_genes": int(measurable.sum()),
            "median_paired_spearman": paired,
            "median_shuffled_spearman": float(np.median(null)),
            "shuffled_q95": float(np.quantile(null, 0.95)),
        }
    print(json.dumps(dict(cells=len(cells), genes=len(genes), contig=contig,
                          start=lo, end=hi, **result), sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("fragment_prefix", type=Path)
    parser.add_argument("gtf", type=Path)
    parser.add_argument("archive", help="Original ARC tar archive or - for stdin")
    parser.add_argument("--contig", default="chr1")
    parser.add_argument("--contig-length", type=int, required=True)
    parser.add_argument("--cells", type=int, default=256)
    parser.add_argument("--decay", type=float, default=5000)
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        if args.archive == "-":
            compare(Path(work), args, sys.stdin.buffer)
        else:
            with open(args.archive, "rb") as archive:
                compare(Path(work), args, archive)
