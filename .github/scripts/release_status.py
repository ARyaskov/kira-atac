"""Validate the checked-out tag and identify safe crates.io publication retries."""

import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tomllib
from urllib.error import HTTPError
from urllib.request import Request, urlopen

NAME = "kira-atac"
INDEX = "https://index.crates.io/ki/ra/kira-atac"


def fetch(url):
    request = Request(url, headers={"User-Agent": "kira-atac-release (github.com/ARyaskov/kira-atac)",
                                    "Cache-Control": "no-cache"})
    with urlopen(request, timeout=30) as response:
        return response.read()


def registry_status(version):
    try:
        data = fetch(INDEX)
    except HTTPError as error:
        with error:
            if error.code != 404:
                raise
            return "bootstrap"
    entries = [json.loads(line) for line in data.splitlines()]
    if not entries or any(entry["name"] != NAME or not entry["vers"]
                          or not isinstance(entry["vers"], str)
                          or not re.fullmatch("[0-9a-f]{64}", entry["cksum"])
                          or type(entry["yanked"]) is not bool for entry in entries):
        raise ValueError("Invalid crates.io index")
    existing = [entry for entry in entries if entry["vers"] == version]
    if not existing:
        return "available"
    entry, = existing
    if entry["yanked"]:
        raise ValueError("A yanked version cannot be reused")
    # Cargo can omit .cargo_vcs_info.json in SHA-256 Git repositories.
    # Compare the complete archive Cargo would upload, including generated files.
    subprocess.run(["cargo", "package", "--locked", "--no-verify", "-p", NAME], check=True)
    archive = Path("target/package") / f"{NAME}-{version}.crate"
    if hashlib.sha256(archive.read_bytes()).hexdigest() != entry["cksum"]:
        raise ValueError("This version already exists with a different archive checksum")
    return "published"


def git(*args):
    return subprocess.check_output(["git", *args], text=True).strip()


def check_tag(version, tag, event_sha):
    if not re.fullmatch(r"(?:0|[1-9][0-9]*)(?:\.(?:0|[1-9][0-9]*)){2}", version):
        raise ValueError("Expected a stable Cargo version")
    if tag != f"v{version}":
        raise ValueError(f"Expected v{version}")
    revision = git("rev-parse", "HEAD")
    if revision != git("rev-parse", f"{event_sha}^{{commit}}") or revision != git(
            "rev-parse", f"refs/tags/{tag}^{{commit}}"):
        raise ValueError("The event, checkout and current tag must agree")
    git("merge-base", "--is-ancestor", revision, "refs/remotes/origin/main")
    return revision


def main():
    package = tomllib.loads(Path("Cargo.toml").read_text())["package"]
    if package["name"] != NAME:
        raise ValueError("Unexpected package")
    version = package["version"]
    if os.environ["GITHUB_REF_TYPE"] == "tag":
        check_tag(version, os.environ["GITHUB_REF_NAME"], os.environ["GITHUB_SHA"])
        status = registry_status(version)
    else:
        status = "rehearsal"
    print(f"{NAME} {version}: {status}")
    if status == "bootstrap":
        raise SystemExit("Publish the first version manually before enabling Trusted Publishing")
    with Path(os.environ["GITHUB_OUTPUT"]).open("a", encoding="utf-8") as output:
        print(f"status={status}", file=output)


if __name__ == "__main__":
    main()
