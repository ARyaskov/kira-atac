"""Compare ATAC pairs from a public BAM prefix across SAM, BAM and CRAM."""

import argparse
from collections import Counter, defaultdict
import ctypes
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


def copy_alignments(hts, source, mode, destination, count):
    pointer = ctypes.c_void_p
    string = ctypes.c_char_p
    integer = ctypes.c_int

    def api(symbol, result, *params):
        function = getattr(hts, symbol)
        function.restype = result
        function.argtypes = params
        return function

    open_file = api("hts_open", pointer, string, string)
    close_file = api("hts_close", integer, pointer)
    read_header = api("sam_hdr_read", pointer, pointer)
    write_header = api("sam_hdr_write", integer, pointer, pointer)
    read = api("sam_read1", integer, pointer, pointer, pointer)
    write = api("sam_write1", integer, pointer, pointer, pointer)
    source_handle = open_file(bytes(source), b"r")
    if not source_handle:
        raise OSError(f"Cannot open {source}")
    header = read_header(source_handle)
    record = api("bam_init1", pointer)()
    target = open_file(bytes(destination), mode)
    try:
        if not header or not record or not target:
            raise OSError("Cannot initialize alignment copy")
        if mode == b"wc":
            # hts_fmt_option::CRAM_OPT_NO_REF in HTSlib 1.24.
            set_option = api("hts_set_opt", integer, pointer, integer)
            if set_option(target, 11, integer(1)) < 0:
                raise OSError("Cannot enable reference-free CRAM")
        if write_header(target, header) < 0:
            raise OSError("Cannot write alignment header")
        for _ in range(count):
            if read(source_handle, header, record) < 0:
                raise OSError("Input contains fewer than the requested records")
            if write(target, header, record) < 0:
                raise OSError("Cannot write alignment record")
    finally:
        api("bam_destroy1", None, pointer)(record)
        api("sam_hdr_destroy", None, pointer)(header)
        source_status = close_file(source_handle)
        target_status = close_file(target) if target else -1
        if source_status or target_status:
            raise OSError("Cannot close alignment copy")


def template_spans(path):
    by_template = defaultdict(list)
    with path.open() as stream:
        for line in stream:
            if line.startswith("@"):
                continue
            name, flag, contig, start, quality, cigar, mate_contig, mate, *rest = line.split()
            flag, start, quality, mate = map(int, (flag, start, quality, mate))
            tags = rest[3:]
            if flag & (256 | 2048) or not flag & 1 or flag & (4 | 8):
                continue
            group = next((tag[5:] for tag in tags if tag.startswith("RG:Z:")), "")
            by_template[(group, name)].append(
                (flag, contig, start - 1, quality, cigar, mate_contig, mate - 1, tags)
            )
    for mates in by_template.values():
        if len(mates) != 2:
            continue
        left, right = sorted(mates, key=lambda mate: bool(mate[0] & 16))
        if {left[0] & 192, right[0] & 192} != {64, 128}:
            continue
        if left[0] & 16 or not right[0] & 16 or not left[0] & 32 or right[0] & 32:
            continue
        if left[1] != right[1] or left[2] != right[6] or right[2] != left[6]:
            continue
        if any(
            flag & 512 or qual < 30 or qual == 255
            or mate_ctg not in ("=", ctg) or any(tag.startswith("SA:") for tag in tags)
            for flag, ctg, _pos, qual, _cigar, mate_ctg, _mate_pos, tags in mates
        ):
            continue
        ends = [
            rec[2] + sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", rec[4])
                         if op in "MDN=X")
            for rec in (left, right)
        ]
        yield left[1], left[2], ends[0], right[2], ends[1]


def expected_track(spans, mode):
    counts = Counter()
    for chromosome, start, left_end, right_start, end in spans:
        if end - start <= 9:
            continue
        ordered = start <= right_start and left_end <= end
        nested = (start <= right_start and end <= left_end) or (
            right_start <= start and left_end <= end
        )
        if mode == "disjoint" and not (ordered and left_end <= right_start):
            continue
        if mode == "ordered" and not ordered:
            continue
        if mode == "containment" and not (ordered or nested):
            continue
        counts[chromosome, start + 4, end - 5] += 1
    return counts


def validate(binary, source, library, records, root):
    sam = root / "sample.sam"
    copy_alignments(library, source, b"w", sam, records)
    paths = [sam]
    for extension, mode in (("bam", b"wb"), ("cram", b"wc")):
        paths.append(root / f"sample.{extension}")
        copy_alignments(library, sam, mode, paths[-1], records)
    spans = list(template_spans(sam))
    result = {}
    for mode in ("disjoint", "ordered", "containment", "dovetail"):
        expected = expected_track(spans, mode)
        if not expected:
            raise AssertionError(f"No reference fragments for {mode}")
        text = "".join(
            f"{contig}\t{start}\t{end}\tbulk\t{expected[contig, start, end]}\n"
            for contig, start, end in sorted(expected)
        )
        for path in paths:
            actual = subprocess.check_output(
                [binary, "fragments", "--input", path, "--output", "-", "--bulk-barcode",
                 "bulk", "--tn5-shift", "--pair-geometry", mode, "--min-mapq", "30",
                 "--min-length", "1", "--max-length", "1000000"], text=True
            )
            assert actual == text, (path.suffix, mode, len(actual), len(text))
        lengths = Counter()
        for _, start, end in expected:
            lengths[end - start] += 1
        short = sum(count for size, count in lengths.items() if size < 147)
        mono = sum(count for size, count in lengths.items() if 147 <= size < 294)
        fragment_path = root / f"{mode}.tsv"
        fragment_path.write_text(text)
        cache = root / f"{mode}.katac"
        report = root / mode
        subprocess.run(
            [binary, "import-fragments", "--input", fragment_path, "--out", cache,
             "--sample", "source", "--library", "bulk", "--reference", "GRCh38",
             "--coordinates", "tn5-adjusted", "--deduplication", "collapsed"], check=True
        )
        subprocess.run([binary, "qc", "--input", cache, "--out", report], check=True)
        names, values = (report / "cells.tsv").read_text().splitlines()
        fields = dict(zip(names.split("\t"), values.split("\t"), strict=True))
        assert int(fields["nucleosome_free_fragments"]) == short
        assert int(fields["mononucleosome_fragments"]) == mono
        result[mode] = {"pairs": sum(expected.values()), "unique_rows": len(expected),
                        "short": short, "mononucleosome": mono}
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("bam_prefix", type=Path)
    parser.add_argument("--htslib", required=True, type=Path)
    parser.add_argument("--records", default=25_000, type=int)
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        validate(args.binary.resolve(), args.bam_prefix.resolve(),
                 ctypes.CDLL(str(args.htslib)), args.records, Path(work))
