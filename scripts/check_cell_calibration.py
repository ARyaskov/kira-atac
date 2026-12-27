"""Deterministic source, denominator, negative-control and label-join regressions."""
from pathlib import Path
import argparse
import json
import tempfile

import h5py
import numpy as np

from arc_cell_labels import convert
from check_cell_depth_transfer import thin
from calibrate_cells import HEADER, fit, read, evaluate, FRIP, HITS


def checks(root, binary):
    raw, metrics, labels = (root / n for n in ("raw.h5", "metrics", "labels.gz"))
    with h5py.File(raw, "w") as h:
        m = h.create_group("matrix")
        m["barcodes"] = [b"B", b"C", b"A"]
        m["features/feature_type"] = [b"Gene Expression"] * 500 + [b"Peaks"]
        m["features/name"] = [b"CD3D"] + [b"other"] * 500
        # B has high ATAC counts only. C has 499 genes, one stored zero and a duplicate.
        m["indices"] = [500, *range(500), 0, *range(500)]
        m["data"] = [50000, *([2] * 499), 0, 2, *([2] * 500)]
        m["indptr"] = [0, 1, 502, 1002]
    metrics.write_text("barcode,atac_fragments,atac_peak_region_fragments,is_cell\n"
                       "A,2,1,0\nB,1,1,1\nC,7,3,1\nD,1,0,1\n")
    convert(metrics, raw, "test", labels)
    _, rows = read(labels)
    assert [v[2] for v in rows.values()] == ["cell", "background", "unknown", "unknown"]
    assert rows["A"][3] == "CD3D"
    assert rows["D"][3] == "missing"
    training = root / "train"
    header = "\t".join(HEADER) + "\n"
    training.write_text(header + "dev\tp\t100\t50\tcell\tpositive\n"
                        + "".join(f"dev\tb{i}\t{1 if i % 2 else 100}\t1\tbackground\tnegative\n"
                                  for i in range(10000)))
    model, _ = fit(training, "fixture", 0.001, 0.95)
    assert (model["minimum_hits"], model["minimum_frip_percent"]) == (50, 50)
    assert np.isclose(model["training_fpr_upper"],
                      1 - (0.05 / (len(HITS) * len(FRIP)))**(1/10000))
    # A separately thinned table and in-memory training must agree.
    thin(training, root / "sample.gz", 0.5, np.random.SeedSequence([123, 50]).spawn(1)[0])
    matched, stats = fit(training, "fixture", 0.01, 0.95, 50, 123)
    assert "retain-50.seed-123" in matched["label_source"]
    assert (matched, stats) == fit(root / "sample.gz", matched["label_source"], 0.01, 0.95)
    assert matched["training_background"] < model["training_background"]
    model_path = root / "model"
    model_path.write_text(json.dumps(model))
    holdout = root / "holdout"
    holdout.write_text(header + "test\tp\t100\t50\tcell\tpositive\n"
                       "test\tp0\t0\t0\tcell\tpositive\n"
                       "test\tb0\t200\t50\tbackground\tnegative\n"
                       "test\tmissing\t100\t50\tunknown\tunknown\n")
    for i, fraction in enumerate((0.0, 0.5, 0.5, 1.0)):
        thin(holdout, root / f"depth{i}.gz", fraction, 32)
    inputs = read(holdout)[1]
    empty, half, repeated, full = [read(root / f"depth{i}.gz")[1] for i in range(4)]
    assert full == inputs and half == repeated and half != full
    assert empty.keys() == inputs.keys()
    for key, (depth, hits, label, strata) in inputs.items():
        assert empty[key] == (0, 0, label, strata)
        sampled, inside, *metadata = half[key]
        assert metadata == [label, strata]
        assert 0 <= inside <= hits and 0 <= sampled - inside <= depth - hits
    report = evaluate(binary, holdout, model_path)
    assert report["sensitivity"]["rate"] == 0.5
    assert report["background_rate"]["events"] == 0
    assert report["unlabelled_calls"] == 1
    for fn in [lambda: fit(training, "fixture", 0.01, 0.95, 0),
               lambda: fit(training, "fixture", 0.01, 0.95, 101),
               lambda: fit(training, "fixture", 0.01, 0.95, 10, -1),
               lambda: evaluate(binary, training, model_path),
               lambda: fit(holdout, "fixture", 0.001, 0.95)]:
        try:
            fn()
        except ValueError:
            continue
        raise AssertionError("Accepted leakage or insufficient negative controls")
    print("Verified sparse RNA labels, frozen decisions, denominators and abstention")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    with tempfile.TemporaryDirectory() as folder:
        checks(Path(folder), parser.parse_args().binary)
