"""Exercise mate geometry with the same named reads in SAM, BAM and CRAM."""

import argparse
import ctypes as c
from ctypes.util import find_library
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def convert(hts, source, destination, reference):
    ptr = c.c_void_p
    string = c.c_char_p

    def bind(symbol, result, *args):
        call = getattr(hts, symbol)
        call.restype = result
        call.argtypes = args
        return call

    open_file = bind("hts_open", ptr, string, string)
    close = bind("hts_close", c.c_int, ptr)
    read_header = bind("sam_hdr_read", ptr, ptr)
    set_reference = bind("hts_set_fai_filename", c.c_int, ptr, string)
    write_header = bind("sam_hdr_write", c.c_int, ptr, ptr)
    read = bind("sam_read1", c.c_int, ptr, ptr, ptr)
    write = bind("sam_write1", c.c_int, ptr, ptr, ptr)
    src = open_file(bytes(source), b"r")
    dst = open_file(bytes(destination), b"wc" if destination.suffix == ".cram" else b"wb")
    if not src or not dst:
        raise OSError("cannot open alignment files")
    header = read_header(src)
    record = bind("bam_init1", ptr)()
    try:
        if not header or not record or set_reference(dst, bytes(reference)) < 0:
            raise OSError("cannot initialize alignment writer")
        if write_header(dst, header) < 0:
            raise OSError("cannot write header")
        while (status := read(src, header, record)) >= 0:
            if write(dst, header, record) < 0:
                raise OSError("cannot write alignment")
        if status != -1:
            raise OSError("SAM read failure")
    finally:
        bind("bam_destroy1", None, ptr)(record)
        bind("sam_hdr_destroy", None, ptr)(header)
        if close(src) or close(dst):
            raise OSError("alignment close failure")


def verify(binary, hts, root):
    ref = root / "ref.fa"
    ref.write_text(">chr1\n" + "A" * 1000 + "\n")
    Path(str(ref) + ".fai").write_text("chr1\t1000\t6\t1000\t1001\n")
    sam = root / "geometry.sam"
    # Known 0-based 5-prime spans. One 170 bp template and three short
    # templates allow a second, independent check on the QC length ratio.
    designs = [(0, 160, 10), (200, 206, 10), (300, 302, 20),
               (403, 400, 10), (520, 500, 10)]
    with sam.open("w") as out:
        out.write("@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\n")
        for i, (start, reverse, width) in enumerate(designs):
            for flag, pos, mate, n in [(99, start, reverse, width), (147, reverse, start, 10)]:
                out.write(f"q{i}\t{flag}\tchr1\t{pos+1}\t60\t{n}M\t=\t{mate+1}\t0\t"
                          f"{'A'*n}\t{'I'*n}\tCB:Z:C\n")
    spans = [(0, 170), (200, 216), (300, 312), (403, 410)]
    for ext in ("sam", "bam", "cram"):
        source = sam.with_suffix("." + ext)
        if source != sam:
            convert(hts, sam, source, ref)
        for number, mode in enumerate(("disjoint", "ordered", "containment", "dovetail"), 1):
            text = subprocess.check_output(
                [binary, "fragments", "--input", source, "--output", "-",
                 "--reference-fasta", ref, "--pair-geometry", mode], text=True)
            expected = "".join(f"chr1\t{a}\t{b}\tC\t1\n" for a, b in spans[:number])
            assert text == expected, (ext, mode, text)
            if ext == "cram":
                fragment = root / f"{mode}.tsv"
                fragment.write_text(text)
                cache = root / (mode + ".katac")
                subprocess.run([binary, "import-fragments", "--input", fragment, "--out",
                                cache, "--sample", "s", "--library", "l", "--reference", "r"],
                               check=True)
                subprocess.run([binary, "qc", "--input", cache, "--out", root / mode], check=True)
                header, values = (root / mode / "cells.tsv").read_text().splitlines()
                ratio = dict(zip(header.split("\t"), values.split("\t")))["nucleosome_signal"]
                assert (ratio == "NA" if number == 1 else float(ratio) == 1 / (number - 1))
        print(ext, "all four mate policies verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--htslib", default=find_library("hts"))
    args = parser.parse_args()
    if not args.htslib:
        parser.error("provide the HTSlib shared library with --htslib")
    with TemporaryDirectory() as tmp:
        verify(args.binary.resolve(), c.CDLL(args.htslib), Path(tmp))
