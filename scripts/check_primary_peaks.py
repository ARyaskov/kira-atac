"""Evaluate full-depth local peaks on the human nuclear primary chromosomes."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import tempfile

from check_atac_chemistries import bed, labels, overlap


def verify(binary, fragments, singlecell, peaks, sizes, root):
    primary = {"chr" + str(i) for i in [*range(1, 23), "X", "Y"]}
    lengths = {c: int(n) for c, n in map(str.split, sizes.read_text().splitlines()) if c in primary}
    if lengths.keys() != primary:
        raise ValueError("expected all 24 primary nuclear chromosomes")
    reference = [region for region in bed(peaks) if region[0] in primary]
    if not reference or any(end > lengths[c] for c, _, end in reference):
        raise ValueError("reference peaks disagree with the dictionary")
    genome = root / "genome.sizes"
    genome.write_text("".join(f"{c}\t{lengths[c]}\n" for c in sorted(primary)))
    selected = {x.encode() for x in labels(singlecell)}
    allowed = {c.encode() for c in primary}
    observed = set()
    output = root / "local.bed"
    count = 0
    with subprocess.Popen([binary, "call-peaks", "--method", "local", "--adjusted-fragments",
                           "--input", "-", "--out", output, "--sizes", genome,
                           "--peak-boundaries", "tested"], stdin=subprocess.PIPE) as process:
        with gzip.open(fragments) as source:
            for line in source:
                if line.startswith(b"#"):
                    continue
                chrom, _, _, barcode, _ = line.split(b"\t", 4)
                if barcode in selected and chrom in allowed:
                    observed.add(barcode)
                    process.stdin.write(line)
                    count += 1
        process.stdin.close()
        if process.wait():
            raise RuntimeError("peak calling failed")
    if not observed or observed != selected:
        raise ValueError("missing producer barcodes on primary chromosomes")
    called = list(bed(output))
    print(json.dumps(dict(cells=len(selected), rows=count, called=len(called),
                          producer=len(reference), **overlap(called, reference))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("binary", "fragments", "singlecell", "peaks", "sizes"):
        parser.add_argument(name, type=Path)
    with tempfile.TemporaryDirectory() as tmp:
        verify(**vars(parser.parse_args()), root=Path(tmp))
