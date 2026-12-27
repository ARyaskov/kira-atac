#!/usr/bin/env python3
"""Fit on one labelled library and independently score frozen cell decisions."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import beta


HEADER = ["library", "barcode", "fragments", "fragments_in_peaks", "label", "strata"]
HITS = (5, 10, 20, 50, 100, 200, 500, 1000)
FRIP = (0, 10, 20, 30, 40, 50, 60, 70, 80)


def valid(value):
    return bool(value) and value.isprintable() and not any(ch.isspace() for ch in value)


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    rows = {}
    library = None
    with opener(path, "rt") as handle:
        reader = csv.reader(handle, delimiter="\t")
        if next(reader, None) != HEADER:
            raise ValueError("Expected a labelled ATAC count table")
        for lib, barcode, d, k, label, strata in reader:
            if not valid(lib) or not valid(barcode) or barcode in rows:
                raise ValueError("Invalid or repeated library/barcode key")
            library = library or lib
            if lib != library:
                raise ValueError("Supply a single library per table")
            if label not in ("cell", "background", "unknown") or not valid(strata):
                raise ValueError("Expected cell, background or unknown and a stratum")
            if not all(t.isascii() and t.isdecimal() for t in (d, k)):
                raise ValueError("Expected integer counts")
            depth, hits = int(d), int(k)
            if not 0 <= hits <= depth <= np.iinfo(np.int64).max // 100:
                raise ValueError("Invalid or unsupported counts")
            rows[barcode] = depth, hits, label, strata
    if not rows:
        raise ValueError("Empty library")
    return library, rows


def arrays(rows):
    depth, hits, label = (np.fromiter((r[i] for r in rows.values()), dtype=dtype)
                          for i, dtype in enumerate((np.int64, np.int64, "U10")))
    return depth, hits, label == "cell", (label == "background") & (depth > 0)


def upper(k, n, alpha):
    return 1.0 if k == n else float(beta.isf(alpha, k + 1, n - k))


def subsample(depth, hits, fraction, seed):
    rng = np.random.default_rng(seed)
    kept = rng.binomial(hits, fraction)
    return kept + rng.binomial(depth - hits, fraction), kept


def fit(path, source, fpr, confidence, retain_percent=100, seed=78261):
    if not 1 <= retain_percent <= 100 or seed < 0:
        raise ValueError("Expected 1 to 100 percent and a nonnegative seed")
    if not valid(source) or not 0 < fpr < 1 or not 0 < confidence < 1:
        raise ValueError("Invalid label source or probability")
    library, rows = read(path)
    depth, hits, cell, background = arrays(rows)
    if retain_percent < 100:
        stream = np.random.SeedSequence([seed, retain_percent]).spawn(1)[0]
        depth, hits = subsample(depth, hits, retain_percent / 100, stream)
        background &= depth > 0
        source = f"{source}.retain-{retain_percent}.seed-{seed}.numpy-{np.__version__}"
    n, m = int(cell.sum()), int(background.sum())
    if not min(n, m):
        raise ValueError("Need labelled cells and observed negative controls")
    alpha = (1 - confidence) / (len(HITS) * len(FRIP))
    best = None
    for percent in FRIP:
        frip_pass = hits * 100 >= depth * percent
        for threshold in HITS:
            accepted = frip_pass & (hits >= threshold)
            fp = int((accepted & background).sum())
            bound = upper(fp, m, alpha)
            tp = int((accepted & cell).sum())
            if tp and bound <= fpr:
                # Prefer higher sensitivity, fewer false calls, then stricter count and FRiP.
                best = max(best or (), (tp, -fp, threshold, percent, bound))
    if not best:
        raise ValueError("No supported operating point at the requested background error limit")
    tp, neg_fp, minimum, percent, bound = best
    return dict(schema_version=1, training_library=library, label_source=source,
                minimum_hits=minimum, minimum_frip_percent=percent, training_cells=n,
                training_background=m, training_fpr_upper=bound, maximum_fpr=fpr,
                confidence=confidence), dict(tp=tp, fp=-neg_fp, sensitivity=tp/n)


def proportion(k, n):
    return dict(events=k, n=n, rate=k/n if n else None,
                interval=[0.0 if not k else float(beta.ppf(0.025, k, n-k+1)),
                          upper(k, n, 0.025)] if n else None)


def evaluate(binary, path, model_path):
    model = json.loads(model_path.read_text())
    library, rows = read(path)
    if library == model["training_library"]:
        raise ValueError("Training and evaluation libraries must differ")
    depth, hits, cell, background = arrays(rows)
    if not cell.any() or not background.any():
        raise ValueError("Holdout requires positive and observed background labels")
    accepted = (hits >= model["minimum_hits"]) & (
        hits * 100 >= depth * model["minimum_frip_percent"])
    with TemporaryDirectory() as scratch:
        counts, output = Path(scratch) / "counts", Path(scratch) / "calls"
        with counts.open("w") as stream:
            stream.write("barcode\tfragments\tfragments_in_peaks\n")
            for key, (d, k, _, _) in rows.items():
                if d:
                    stream.write(f"{key}\t{d}\t{k}\n")
        subprocess.run([binary, "call-cells", "--barcode-counts", "--input", counts,
                        "--cell-calibration", model_path, "--library", library, "--out", output],
                       check=True)
        qc = output / "qc"
        summary = json.loads((qc / "cell_selection.json").read_text())
        if (summary["calling_method"] != "frozen_peak_thresholds"
                or summary["called_cells"] != int(accepted.sum())):
            raise ValueError("Summary disagrees with the frozen model")
        expected = {b: bool(flag) for b, row, flag in zip(rows, rows.values(), accepted, strict=True)
                    if row[0]}
        with (qc / "barcode_decisions.tsv").open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                flag = str(expected.pop(row["barcode"])).lower()
                if (row["called_cell"] != flag or row["retained"] != flag
                        or row["call_p_value"] != "NA" or row["call_q_value"] != "NA"):
                    raise ValueError("A public decision disagrees with the frozen model")
        if expected:
            raise ValueError("Missing public decisions")

    def rates(mask):
        return proportion(int((accepted & mask).sum()), int(mask.sum()))

    by_label = {}
    for i, (_, _, label, strata) in enumerate(rows.values()):
        if label == "cell":
            for tag in set(strata.split(",")):
                by_label.setdefault(tag, []).append(i)
    by_depth = {str(lo): rates(cell & (depth >= lo) & (depth < hi))
                for lo, hi in [(0, 1), (1, 100), (100, 1000), (1000, 10000), (10000, 2**62)]}
    return dict(library=library, model=model, sensitivity=rates(cell), background_rate=rates(background),
                unlabelled_calls=int((accepted & ~cell & ~background).sum()),
                sensitivity_by_minimum_depth=by_depth,
                sensitivity_by_label={tag: proportion(int(accepted[ix].sum()), len(ix))
                                      for tag, ix in sorted(by_label.items())})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    train = modes.add_parser("fit")
    train.add_argument("training", type=Path)
    train.add_argument("model", type=Path)
    train.add_argument("--source", required=True)
    train.add_argument("--maximum-fpr", type=float, default=0.001)
    train.add_argument("--confidence", type=float, default=0.95)
    train.add_argument("--retain-percent", type=int, default=100,
                       help="Thin training fragments to this percentage before fitting")
    train.add_argument("--seed", type=int, default=78261, help="Training subsampling seed")
    test = modes.add_parser("evaluate")
    test.add_argument("binary", type=Path)
    test.add_argument("holdout", type=Path)
    test.add_argument("model", type=Path)
    args = parser.parse_args()
    if args.mode == "fit":
        model, stats = fit(args.training, args.source, args.maximum_fpr, args.confidence,
                           args.retain_percent, args.seed)
        with args.model.open("x") as handle:
            print(json.dumps(model, indent=2), file=handle)
        print(json.dumps(stats))
    else:
        print(json.dumps(evaluate(args.binary, args.holdout, args.model), indent=2))


if __name__ == "__main__":
    main()
