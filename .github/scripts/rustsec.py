"""Evaluate cargo-audit without suppressing vulnerability or advisory output."""

import json
from pathlib import Path
import subprocess
import tomllib

# See SECURITY.md. A new caller or version requires a fresh review.
REVIEWED = {
    ("RUSTSEC-2026-0253", "unsound", "lru", "0.16.4"): {
        ("zarrs", "0.23.14"), ("zarrs_filesystem", "0.3.14"),
    },
    ("RUSTSEC-2024-0436", "unmaintained", "paste", "1.0.15"): {
        ("zarrs", "0.23.14"), ("zarrs_data_type", "0.9.0"), ("zarrs_plugin", "0.4.1"),
    },
}


def evaluate(report, packages):
    findings = report["vulnerabilities"]
    if report["settings"]["ignore"] or not report["database"]["advisory-count"]:
        raise ValueError("Incomplete RustSec scan")
    if findings["found"] or findings["count"] or findings["list"]:
        for issue in findings["list"]:
            print(issue["advisory"]["id"], issue["advisory"]["title"])
        raise ValueError("RustSec vulnerabilities are blocking")
    for kind, warnings in report["warnings"].items():
        for item in warnings:
            advisory, package = item["advisory"], item["package"]
            name, version = package["name"], package["version"]
            key = (advisory["id"], kind, name, version)
            parents = {(p["name"], p["version"]) for p in packages
                       if any(d.split()[0] == name for d in p.get("dependencies", []))}
            if (key not in REVIEWED or parents != REVIEWED[key] or advisory["aliases"]
                    or item["kind"] != kind or advisory["informational"] != kind
                    or advisory["package"] != name):
                raise ValueError(f"Unreviewed RustSec warning: {key} via {sorted(parents)}")
            if name == "lru" and not {("zarrs_storage", "0.4.5"), ("zarrs_chunk_grid", "0.5.1")} <= {
                (p["name"], p["version"]) for p in packages
            }:
                raise ValueError("Review the Zarr cache key types again")
            print(f"::warning::{advisory['id']} on {name} {version} ({kind}), see SECURITY.md")


if __name__ == "__main__":
    scan = subprocess.run(["cargo", "audit", "--json"], stdout=subprocess.PIPE)
    evaluate(json.loads(scan.stdout), tomllib.loads(Path("Cargo.lock").read_text())["package"])
    scan.check_returncode()
