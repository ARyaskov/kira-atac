"""Test same-tissue consensus versus matched cross-tissue controls in ENCODE."""
import argparse
import hashlib
from itertools import combinations
import json
from pathlib import Path
import statistics
import subprocess
from tempfile import TemporaryDirectory

from check_peak_replicates import bed, union, support


# Each pair is one donor. The first tissue is pancreas, the second left ventricle.
DONORS = {
    "ENCDO575WHY": ("ENCSR808ZMK", "ENCSR204PZT"),
    "ENCDO528BHB": ("ENCSR918TVE", "ENCSR399OSE"),
    "ENCDO856ZOJ": ("ENCSR705KEB", "ENCSR925LGW"),
}
TISSUES = ("pancreas", "heart left ventricle")


def load(root, donor, tissue, accession):
    experiment = json.loads((root / f"{accession}.json").read_bytes())
    donors = {r["library"]["biosample"]["donor"]["accession"] for r in experiment["replicates"]}
    if (donors != {donor} or experiment["accession"] != accession
            or experiment["biosample_ontology"]["term_name"] != tissue
            or experiment["assay_title"] != "ATAC-seq"):
        raise ValueError(f"unexpected donor, tissue or assay for {accession}")
    file, = [
        f for f in experiment["files"] if f.get("assembly") == "GRCh38"
        and f["output_type"] == "IDR thresholded peaks"
        and f["status"] == "released" and f["file_format"] == "bed"]
    path = root / Path(file["href"]).name
    if hashlib.md5(path.read_bytes(), usedforsecurity=False).hexdigest() != file["md5sum"]:
        raise ValueError(f"ENCODE checksum mismatch for {path.name}")
    spans = union(bed(path))
    if not spans:
        raise ValueError(f"empty peak set for {accession}")
    return path, spans


def bases(spans):
    return sum(b - a for regions in spans.values() for a, b in regions)


def jaccard(a, b):
    common = sum(r - l for _, l, r, n in support([a, b]) if n == 2)
    return common / (bases(a) + bases(b) - common)


def verify(binary, root, tmp):
    groups = {t: {} for t in TISSUES}
    files = set()
    for donor, experiments in DONORS.items():
        for tissue, accession in zip(TISSUES, experiments):
            path, spans = load(root, donor, tissue, accession)
            if path in files:
                raise ValueError("reused library")
            files.add(path)
            groups[tissue][donor] = (path, spans)
    result = {}
    for i, (tissue, libraries) in enumerate(groups.items()):
        out = tmp / f"{i}.bed"
        cli = [binary, "consensus-peaks", "--min-samples", "2", "--out", out]
        for donor, (path, _) in libraries.items():
            cli.extend(["--input", f"{donor}={path}"])
        subprocess.run(cli, check=True)
        expected = union((c, a, b) for c, a, b, n in support([x[1] for x in libraries.values()]) if n >= 2)
        if not expected or union(bed(out)) != expected:
            raise ValueError(f"consensus mismatch for {tissue}")
        within = [jaccard(x[1], y[1]) for x, y in combinations(libraries.values(), 2)]
        result[tissue] = dict(consensus=bases(expected), within=within, median=statistics.median(within))
    result["matched_cross_tissue"] = {
        donor: jaccard(*(groups[t][donor][1] for t in TISSUES)) for donor in DONORS
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        verify(args.binary.resolve(), args.root.resolve(), Path(tmp))
