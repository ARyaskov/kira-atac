#!/usr/bin/env python3
"""Compare local peak calls from bounded alignment inputs of separate donors."""

import argparse
from collections import Counter
import ctypes
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from check_atac_chemistries import overlap
from check_peak_replicates import bed, support, union
from check_real_atac_alignments import copy_alignments, expected_track, template_spans


def fragments(binary, hts, path, records, root, donor, chromosome):
    source = root / f"{donor}.sam"
    copy_alignments(hts, path, b"w", source, records)
    output = root / f"{donor}.raw"
    subprocess.run([binary, "fragments", "--input", source, "--output", output,
                    "--bulk-barcode", donor, "--tn5-shift", "--pair-geometry", "ordered"],
                   check=True)
    observed = Counter()
    for row in output.read_text().splitlines():
        chrom, start, end, barcode, support_count = row.split("\t")
        assert barcode == donor
        observed[chrom, int(start), int(end)] = int(support_count)
    expected = expected_track(template_spans(source), "ordered")
    assert observed == expected, f"coordinate and support oracle differs for {donor}"
    return {(start, end): count for (chrom, start, end), count in observed.items()
            if chrom == chromosome}


def verify(args, root):
    binary = args.binary.resolve()
    hts = ctypes.CDLL(args.htslib)
    raw = {donor: fragments(binary, hts, path, args.records, root, donor, args.chromosome)
           for donor, path in [("donor-a", args.first), ("donor-b", args.second)]}
    if not all(raw.values()):
        raise ValueError("both alignment subsets must contain common chromosome fragments")
    left = max(min(start for start, _ in fragments) for fragments in raw.values())
    right = min(max(end for _, end in fragments) for fragments in raw.values())
    # The default local caller uses 500 bp bins. Match the shared
    # interval to that grid so all retained tested windows are complete.
    left, right = ((left + 499) // 500) * 500, (right // 500) * 500
    if right - left < 10000:
        raise ValueError("shared interval must cover at least 10 kb")
    sizes, mask = root / "sizes.tsv", root / "mask.bed"
    sizes.write_text(f"{args.chromosome}\t{right}\n")
    mask.write_text(f"{args.chromosome}\t0\t{left}\n" if left else "")
    beds = {}
    counts = {}
    for donor, values in raw.items():
        data = root / f"{donor}.tsv"
        selected = [(start, end, n) for (start, end), n in values.items()
                    if left <= start and end <= right]
        data.write_text("".join(f"{args.chromosome}\t{s}\t{e}\t{donor}\t{n}\n"
                                for s, e, n in selected))
        cache, output = root / f"{donor}.katac", root / f"{donor}.bed"
        subprocess.run([binary, "import-fragments", "--input", data, "--out", cache,
                        "--sample", donor, "--library", donor, "--reference", args.assembly,
                        "--sizes", sizes, "--deduplication", "collapsed",
                        "--coordinates", "tn5-adjusted"], check=True)
        subprocess.run([binary, "call-peaks", "--input", cache, "--out", output, "--sizes", sizes,
                        "--method", "local", "--peak-boundaries", "tested", "--blacklist", mask],
                       check=True)
        beds[donor] = output
        counts[donor] = {"fragments": len(selected), "peaks": len(list(bed(output)))}

    consensus = root / "consensus.bed"
    subprocess.run([binary, "consensus-peaks", "--input", f"donor-a={beds['donor-a']}",
                    "--input", f"donor-b={beds['donor-b']}", "--out", consensus], check=True)
    a, b = [list(bed(path)) for path in beds.values()]
    expected = union((chrom, start, end) for chrom, start, end, n in support([union(a), union(b)])
                     if n == 2)
    assert union(bed(consensus)) == expected
    print(json.dumps({"interval": [args.chromosome, left, right], "assembly": args.assembly,
                      "records_per_donor": args.records, "counts": counts,
                      **overlap(a, b)}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("--htslib", required=True, type=Path)
    parser.add_argument("--records", type=int, default=10000)
    parser.add_argument("--chromosome", default="chr1")
    parser.add_argument("--assembly", required=True)
    args = parser.parse_args()
    if args.records < 1:
        parser.error("records must be positive")
    with TemporaryDirectory(prefix="atac-local-donors-") as work:
        verify(args, Path(work))
