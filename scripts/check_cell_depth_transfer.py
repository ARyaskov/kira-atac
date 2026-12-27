"""Compare frozen and depth-matched calibration with identical thinned holdouts."""

import argparse
import csv
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from calibrate_cells import HEADER, arrays, evaluate, fit, read, subsample


def thin(source, output, fraction, seed):
    library, rows = read(source)
    depth, hits, _, _ = arrays(rows)
    total, kept = subsample(depth, hits, fraction, seed)
    with gzip.open(output, "xt", compresslevel=1) as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        for i, (barcode, (_, _, label, strata)) in enumerate(rows.items()):
            writer.writerow([library, barcode, total[i], kept[i], label, strata])
    return library


def benchmark(binary, training, holdout, model, root, percent):
    test = root / "holdout.tsv.gz"
    streams = np.random.SeedSequence([78261, percent]).spawn(2)
    original = json.loads(model.read_text())
    candidate, stats = fit(training, original["label_source"], original["maximum_fpr"],
                           original["confidence"], percent)
    if original["training_library"] != candidate["training_library"]:
        raise ValueError("Full-depth model must come from the same training library")
    if candidate["training_library"] == thin(holdout, test, percent / 100, streams[1]):
        raise ValueError("Cannot transfer within a library")
    new_model = root / "matched.json"
    new_model.write_text(json.dumps(candidate))
    return dict(percent=percent, training=stats, frozen=evaluate(binary, test, model),
                matched=evaluate(binary, test, new_model))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("binary", "training", "holdout", "model"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    output = []
    for percent in (10, 1):
        with TemporaryDirectory() as scratch:
            output.append(benchmark(**vars(args), root=Path(scratch), percent=percent))
    print(json.dumps(dict(numpy=np.__version__, panels=output), indent=2))


if __name__ == "__main__":
    main()
