"""Validate the release toolchain and package an already-built binary."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import zipfile


def package_version():
    rust_version = subprocess.check_output(["rustc", "--version"], text=True).split()[1]
    if rust_version != "1.100.1":
        raise SystemExit(f"Expected rustc 1.100.1, received {rust_version}")
    metadata = json.loads(subprocess.check_output(
        ["cargo", "metadata", "--locked", "--no-deps", "--format-version", "1"]
    ))
    version = next(package["version"] for package in metadata["packages"]
                   if package["name"] == "kira-atac")
    if os.environ.get("GITHUB_REF_TYPE") == "tag":
        if os.environ["GITHUB_REF_NAME"] not in (version, f"v{version}"):
            raise SystemExit(f"The Git tag must match {version} or v{version}")
    return version


def package_binary(target, suffix, version, output, *, native=False):
    filename = f"kira-atac{suffix}"
    files = [
        (Path("target") / ("" if native else target) / "release" / filename, filename),
        (Path("LICENSE"), "LICENSE"),
        (Path("README.md"), "README.md"),
        (Path("SECURITY.md"), "SECURITY.md"),
    ]
    files.extend((source, source.as_posix()) for folder in ("docs", "benchmarks")
                 for source in sorted(Path(folder).glob("*")) if source.is_file())
    output.mkdir(exist_ok=True)
    name = f"kira-atac-v{version}-{target}"
    if suffix == ".exe":
        archive = output / f"{name}.zip"
        with zipfile.ZipFile(archive, "x", zipfile.ZIP_DEFLATED) as bundle:
            for source, member in files:
                bundle.write(source, member)
    else:
        archive = output / f"{name}.tar.gz"
        with tarfile.open(archive, "x:gz") as bundle:
            for source, member in files:
                bundle.add(source, arcname=member)
    with archive.open("rb") as data:
        digest = hashlib.file_digest(data, "sha256").hexdigest()
    archive.with_name(f"{archive.name}.sha256").write_text(
        f"{digest}  {archive.name}\n", encoding="ascii", newline="\n"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--target")
    mode.add_argument("--native", action="store_true", help="Package the host build in target/release")
    parser.add_argument("--suffix", choices=["", ".exe"], default="")
    parser.add_argument("--out-dir", type=Path, default=Path("dist"))
    args = parser.parse_args()
    version = package_version()
    if args.native:
        host = subprocess.check_output(["rustc", "--print", "host-tuple"], text=True).strip()
        suffix = ".exe" if os.name == "nt" else ""
        package_binary(host, suffix, version, args.out_dir, native=True)
    elif args.target:
        package_binary(args.target, args.suffix, version, args.out_dir)


if __name__ == "__main__":
    main()
