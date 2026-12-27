"""Compare exact KIRA differential tests with independent bulk ATAC enumeration."""

import argparse
import csv
import gzip
import hashlib
import itertools
import math
from pathlib import Path
import re
import subprocess
import tarfile
import tempfile


ARCHIVE_SHA256 = "b03897e7f7ef15850251827d576f046c1ef277d764e8ffcf42ffdd3bb8e32c88"
METADATA_SHA256 = "c4316f275d9aec240ac526def402a69b852f04560b4eb3336d1232515c665552"


def validate_sha(path, expected):
    with path.open("rb") as stream:
        value = hashlib.file_digest(stream, "sha256").hexdigest()
    if value != expected:
        raise ValueError(f"unexpected source digest for {path.name}: {value}")


def samples(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        rows = [row for row in csv.reader(stream, delimiter="\t") if row]
    accessions = next(row[1:] for row in rows if row[0] == "!Sample_geo_accession")
    phenotypes = next(row[1:] for row in rows if row[0] == "!Sample_characteristics_ch1"
                      and all(x.startswith("Sex: ") for x in row[1:]))
    by_sex = {sex: [] for sex in ("F", "M")}
    for accession, field in zip(accessions, phenotypes, strict=True):
        by_sex[field.removeprefix("Sex: ")].append(accession)
    if len(set(accessions)) != 20 or any(len(group) != 10 for group in by_sex.values()):
        raise ValueError("unexpected GEO sample composition")
    records = [
        (accession, sex, "A" if index % 2 == 0 else "B")
        for sex, group in by_sex.items()
        for index, accession in enumerate(sorted(group)[:4])
    ]
    return sorted(records)


def read_chromosome_one(path, records):
    matrices = {}
    keep = {record[0] for record in records}
    with tarfile.open(path, "r:") as archive:
        for member in archive:
            match = re.fullmatch(r"(GSM[0-9]+)_S[0-9]+_merged.counts.bed.gz", member.name)
            if not match or match[1] not in keep:
                continue
            if match[1] in matrices or not member.isfile():
                raise ValueError("invalid selected GEO archive member")
            counts = {}
            with gzip.open(archive.extractfile(member), "rt", encoding="utf-8") as stream:
                for line in stream:
                    if not line.startswith("chr1\t"):
                        continue
                    chrom, start, end, tag, count = line.rstrip("\n").split("\t")
                    peak = (chrom, int(start), int(end))
                    if peak in counts or peak[1] >= peak[2] or tag != "atacReadCount" or int(count) < 0:
                        raise ValueError("invalid source BED count record")
                    counts[peak] = int(count)
            matrices[match[1]] = counts
    if matrices.keys() != keep:
        raise ValueError("missing count tables for some selected GEO accessions")
    columns = [matrices[record[0]] for record in records]
    if not columns[0] or any(column.keys() != columns[0].keys() for column in columns[1:]):
        raise ValueError("selected count tables must share the entire chr1 peak axis")
    peaks = sorted(columns[0])
    counts = [[column[peak] for column in columns] for peak in peaks]
    return peaks, counts


def stage_bundle(root, records, peaks, counts):
    mex = root / "counts"
    mex.mkdir()
    with gzip.open(mex / "matrix.mtx.gz", "wt", encoding="utf-8") as stream:
        nnz = sum(value != 0 for row in counts for value in row)
        stream.write(f"%%MatrixMarket matrix coordinate integer general\n{len(peaks)} {len(records)} {nnz}\n")
        for feature, row in enumerate(counts, 1):
            for column, value in enumerate(row, 1):
                if value:
                    stream.write(f"{feature} {column} {value}\n")
    with gzip.open(mex / "barcodes.tsv.gz", "wt", encoding="utf-8") as stream:
        stream.writelines(f"{record[0]}\n" for record in records)
    labels = [f"{chrom}:{start}-{end}" for chrom, start, end in peaks]
    with gzip.open(mex / "features.tsv.gz", "wt", encoding="utf-8") as stream:
        stream.writelines(f"{label}\t{label}\tPeaks\n" for label in labels)
    (mex / "peaks.bed").write_text(
        "".join(f"{chrom}\t{start}\t{end}\n" for chrom, start, end in peaks), encoding="utf-8"
    )
    (root / "groups.tsv").write_text(
        "group_id\tsample_id\n" + "".join(f"{x[0]}\t{x[0]}\n" for x in reversed(records)),
        encoding="utf-8",
    )
    manifest = root / "samples.tsv"
    manifest.write_text(
        "sample_id\tdonor_id\trecorded_sex\tbalanced_relabel\n"
        + "".join(f"{acc}\t{acc}\t{sex}\t{label}\n" for acc, sex, label in reversed(records)),
        encoding="utf-8",
    )
    return labels, manifest


def exact_test(counts, selected):
    number = len(counts[0])
    depths = [sum(col) for col in zip(*counts, strict=True)]
    group_size = len(selected)
    complement = set(range(number)).difference(selected)
    splits = [
        (subset, tuple(set(range(number)).difference(subset)))
        for subset in itertools.combinations(range(number), group_size)
    ]
    values = {}
    for index, row in enumerate(counts):
        norm = [math.log1p(1_000_000 * v / n) / math.log(2) for v, n in zip(row, depths, strict=True)]
        treated = math.fsum(norm[i] for i in selected) / group_size
        control = math.fsum(norm[i] for i in complement) / len(complement)
        observed = treated - control
        # Tolerance covers floating-point ties between full precision means.
        threshold = abs(observed) - 4 * math.ulp(1.0) * number * max(treated + control, 1.0)
        tail = sum(
            abs(
                math.fsum(norm[i] for i in first) / len(first)
                - math.fsum(norm[i] for i in second) / len(second)
            ) >= threshold
            for first, second in splits
        )
        values[index] = (treated, control, observed, tail / len(splits))
    return values


def verify(cli_rows, labels, expected):
    if [item["feature_id"] for item in cli_rows] != labels:
        raise ValueError("differential feature identities differ")
    expected_q = [1.0] * len(labels)
    q = 1.0
    for rank, index in reversed(list(enumerate(sorted(expected, key=lambda i: expected[i][-1]), 1))):
        q = min(q, expected[index][-1] * len(labels) / rank)
        expected_q[index] = q
    worst = 0.0
    probabilities = []
    for index, item in enumerate(cli_rows):
        if (item["permutation_method"], item["permutations"], item["treated_replicates"],
                item["control_replicates"]) != ("exact", "70", "4", "4"):
            raise ValueError("incorrect number of independent samples or exact labelings")
        for field, value in zip(
            ["treated_mean_log2_cpm1", "control_mean_log2_cpm1", "difference_log2_cpm1"],
            expected[index][:3], strict=True,
        ):
            error = abs(value - float(item[field]))
            worst = max(worst, error)
            if error > 2e-13:
                raise ValueError(f"effect disagrees for {labels[index]} in {field}: {error}")
        observed = float(item["p_value"]), float(item["q_value"])
        independently = expected[index][-1], expected_q[index]
        if observed != independently:
            raise ValueError(f"p or BH q disagrees for {labels[index]}: {observed} vs {independently}")
        probabilities.append(observed)
    return worst, sum(p <= .05 for p, _ in probabilities), sum(q <= .05 for _, q in probabilities)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("archive", type=Path, help="GSE69749_RAW.tar")
    parser.add_argument("series", type=Path, help="GSE69749_series_matrix.txt.gz")
    args = parser.parse_args()
    validate_sha(args.archive, ARCHIVE_SHA256)
    validate_sha(args.series, METADATA_SHA256)
    records = samples(args.series)
    peaks, counts = read_chromosome_one(args.archive, records)
    print(f"{len(peaks)} shared chr1 peaks across {len(records)} independent donors", flush=True)
    with tempfile.TemporaryDirectory(prefix="kira-atac-bulk-") as directory:
        root = Path(directory)
        labels, manifest = stage_bundle(root, records, peaks, counts)
        for field, column, treated, control in [("recorded_sex", 1, "M", "F"), ("balanced_relabel", 2, "A", "B")]:
            path = root / f"{field}.tsv"
            subprocess.run(
                [args.executable.resolve(strict=True), "differential", "--allow-legacy",
                 "--input", root, "--metadata", manifest, "--contrast", f"{field},{treated},{control}",
                 "--out", path],
                check=True,
            )
            with path.open(encoding="utf-8") as stream:
                rows = list(csv.DictReader(stream, delimiter="\t"))
            selected = {index for index, record in enumerate(records) if record[column] == treated}
            worst, nominal, discoveries = verify(rows, labels, exact_test(counts, selected))
            print(
                f"{field}: 70 labelings, {len(labels)} exact p and BH q matches, "
                f"max mean or effect difference {worst:.3g}, p<=0.05 {nominal}, q<=0.05 {discoveries}",
                flush=True,
            )


if __name__ == "__main__":
    main()
