#!/usr/bin/env python3
"""Check SAM, BAM and CRAM coordinate counts against HTSlib."""

import argparse
from collections import Counter
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import pysam


def write_fixture(root):
    reference = root / "ref.fa"
    reference.write_text(">chr2\n" + "TGCA" * 500 + "\n>chr1\n" + "ACGT" * 500 + "\n")
    pysam.faidx(str(reference))
    header = {
        "HD": {"VN": "1.6", "SO": "queryname"},
        "SQ": [{"SN": "chr2", "LN": 2000}, {"SN": "chr1", "LN": 2000}],
    }
    sam = root / "reads.sam"
    with pysam.AlignmentFile(str(sam), "w", header=header) as writer:
        for i in range(384):
            start = 10 + i % 28
            end = start + 29 + i % 7
            for first in (True, False):
                read = pysam.AlignedSegment(writer.header)
                read.query_name = f"r{i:05}"
                read.flag = 99 if first else 147
                read.reference_id = read.next_reference_id = i % 2
                read.reference_start, read.next_reference_start = (
                    (start, end) if first else (end, start)
                )
                read.cigarstring = "2S8M1I3M" if first else "2M1D9M3S"
                read.query_sequence = "ACGTTGCATGCATG"
                read.query_qualities = [30] * 14
                read.mapping_quality = 21 if not first and i % 17 == 0 else 60
                read.set_tag("CB", f"cell-{i % 4}")
                writer.write(read)
    return reference, sam


def oracle(path, mode, reference):
    counts = Counter()
    accepted = filtered = 0
    with pysam.AlignmentFile(str(path), mode, reference_filename=str(reference)) as reader:
        records = iter(reader)
        for left in records:
            right = next(records)
            assert left.query_name == right.query_name
            assert left.is_read1 and not left.is_reverse and right.is_read2 and right.is_reverse
            assert left.reference_name == right.reference_name
            assert left.reference_start == right.next_reference_start
            assert right.reference_start == left.next_reference_start
            assert left.get_tag("CB") == right.get_tag("CB")
            if min(left.mapping_quality, right.mapping_quality) < 30:
                filtered += 1
                continue
            # HTSlib exposes clipping lengths as query alignment boundaries.
            start = left.reference_start - left.query_alignment_start + 4
            end = right.reference_end + right.query_length - right.query_alignment_end - 5
            counts[(left.reference_name, start, end, left.get_tag("CB"))] += 1
            accepted += 1
    assert accepted > len(counts) > 0 and filtered > 0
    return counts, accepted, filtered


def run(binary, root):
    reference, sam = write_fixture(root)
    sources = [(sam, "r")]
    for extension, mode in [("bam", "b"), ("cram", "c")]:
        path = root / f"reads.{extension}"
        with pysam.AlignmentFile(str(sam)) as reader, pysam.AlignmentFile(
            str(path), f"w{mode}", template=reader, reference_filename=str(reference)
        ) as writer:
            for record in reader:
                writer.write(record)
        sources.append((path, f"r{mode}"))
    counts, accepted, filtered = oracle(sam, "r", reference)
    expected = "".join(
        f"{contig}\t{start}\t{end}\t{cell}\t{count}\n"
        for (contig, start, end, cell), count in sorted(counts.items())
    )
    for source, mode in sources:
        assert oracle(source, mode, reference) == (counts, accepted, filtered), source.name
        report = root / f"{source.name}.tsv"
        observed = subprocess.check_output(
            [binary, "fragments", "--input", source, "--output", "-",
             "--reference-fasta", reference, "--tn5-shift", "--clipping", "soft",
             "--name-sorted", "--max-pending-pairs", "1", "--alignment-sort-memory", "128",
             "--alignment-report", report], text=True
        )
        assert observed == expected, f"Coordinate or support mismatch for {source.name}"
        stats = dict(line.split("\t") for line in report.read_text().splitlines()[1:])
        for metric, count in [
            ("records", 2 * (accepted + filtered)),
            ("accepted_pairs", accepted),
            ("pairs_with_filtered_mates", filtered),
            ("unique_fragments", len(counts)),
            ("unmatched_records", 0),
        ]:
            assert int(stats[metric]) == count, (source.name, metric, count)
        print(f"{source.name} matched {accepted} accepted pairs, {filtered} filtered pairs, "
              f"and {len(counts)} named coordinate keys.")


def run_real(binary, root, bam, index, region):
    # A bounded region from one bulk library. Retain the actual QNAMEs,
    # flags, positions, sequence, CIGAR and mapping qualities in the slice.
    subset = root / "real.bam"
    with pysam.AlignmentFile(bam, "rb", index_filename=index) as source:
        with pysam.AlignmentFile(str(subset), "wb", template=source) as writer:
            for record in source.fetch(region=region):
                writer.write(record)
    cram = root / "real.cram"
    pending = {}
    expected = Counter()
    all_records = 0
    with pysam.AlignmentFile(str(subset), "rb") as source, pysam.AlignmentFile(
        str(cram), "wc", template=source, format_options=[b"no_ref=1"]
    ) as writer:
        for read in source:
            writer.write(read)
            all_records += 1
            if any((read.is_secondary, read.is_supplementary, read.is_unmapped,
                    read.mate_is_unmapped, read.is_qcfail, not read.is_paired,
                    read.has_tag("SA"), read.mapping_quality not in range(30, 255),
                    read.reference_id != read.next_reference_id)):
                continue
            key = (read.get_tag("RG") if read.has_tag("RG") else None, read.query_name)
            prior = pending.pop(key, None)
            if prior is None:
                pending[key] = read
                continue
            left, right = sorted((prior, read), key=lambda x: x.is_reverse)
            if (left.is_reverse or not right.is_reverse or not left.mate_is_reverse
                or right.mate_is_reverse or left.is_read1 == right.is_read1
                or left.reference_id != right.reference_id
                or left.reference_start != right.next_reference_start
                or right.reference_start != left.next_reference_start
                or left.reference_start > right.reference_start
                or left.reference_end > right.reference_end):
                continue
            expected[(left.reference_name, left.reference_start, right.reference_end)] += 1

    assert expected and all_records > 2 * sum(expected.values())
    expected_tsv = "".join(
        f"{name}\t{start}\t{end}\tbulk\t{count}\n"
        for (name, start, end), count in sorted(expected.items())
    )
    for path in (subset, cram):
        observed = subprocess.check_output(
            [binary, "fragments", "--input", path, "--output", "-", "--bulk-barcode", "bulk",
             "--alignment-sort-memory", "8192"], text=True
        )
        assert observed == expected_tsv, f"Real alignment coordinate or support mismatch for {path.name}"
    print(f"Real {region}: {all_records:,} records produced {sum(expected.values()):,} accepted "
          f"pairs and {len(expected):,} identical fragment rows in BAM and no-reference CRAM.")



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--source-bam", help="Optional indexed real BAM path or URL")
    parser.add_argument("--source-index", help="Optional explicit index path or URL for --source-bam")
    parser.add_argument("--source-region", help="Optional bounded samtools region for --source-bam")
    args = parser.parse_args()
    if args.source_bam and not args.source_region:
        parser.error("--source-bam requires --source-region")
    binary = args.binary.resolve(strict=True)
    print(f"pysam {pysam.__version__}, samtools {pysam.__samtools_version__}", flush=True)
    with TemporaryDirectory(prefix="kira-atac-alignments-") as scratch:
        if args.source_bam:
            run_real(binary, Path(scratch), args.source_bam, args.source_index, args.source_region)
        else:
            run(binary, Path(scratch))


if __name__ == "__main__":
    main()
