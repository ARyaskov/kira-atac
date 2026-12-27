"""Exercise portable Ensembl bundles through kira-bm and the ATAC preparer."""

import argparse
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from check_locked_reference import fixture


def run(cwd, args, *, env=None, reject=None):
    process = subprocess.run(args, cwd=cwd, env=env, text=True, capture_output=True)
    if reject is None:
        assert process.returncode == 0, process.stderr
    else:
        assert process.returncode != 0 and reject in process.stderr, process.stderr
    return process.stdout


def check(root, manager):
    project = root / "project"
    source, lock, old_key, _ = fixture(project)
    payload = source.with_name("ensembl-seed")
    source.rename(payload)
    species = "homo_sapiens@116"
    key = f"ensembl:{species}"
    reference = source / species
    reference.parent.mkdir()
    payload.rename(reference)
    initial = json.loads(lock.read_text())
    entry = initial["entries"].pop(old_key)
    entry.update(id=species, resolved_path=f".kira-bm/ensembl/{species}")
    # The synthetic upstream label is only used by the ATAC fixture.
    entry.pop("options")
    initial["entries"][key] = entry
    lock.write_text(json.dumps(initial))
    portable = root / "portable"
    artifact = portable / "artifacts" / "ensembl" / species
    environment = dict(os.environ, KIRA_BM_CACHE_DIR=str(root / "shared-cache"))

    preparer = Path(__file__).with_name("prepare_locked_reference.py")
    expected = root / "expected"
    run(project, [sys.executable, preparer, lock, key, expected])
    if manager is None:
        # Negative controls also run in environments without an installed CLI.
        shutil.copytree(reference, artifact)
        shutil.copyfile(lock, portable / lock.name)
    else:
        version = run(project, [manager, "--version"]).strip()
        run(project, [manager, "verify"], env=environment)
        run(project, [manager, "bundle", "export", portable, "--key", key], env=environment)
        destination = root / "restored-project"
        destination.mkdir()
        run(destination, [manager, "bundle", "import", portable], env=environment)
        shutil.copyfile(portable / lock.name, destination / lock.name)
        run(destination, [manager, "fetch", "--locked", "--offline", "--non-interactive"],
            env=environment)
        run(destination, [manager, "verify"], env=environment)
        restored = destination / entry["resolved_path"]
        for name in ("genome.fa.gz", "annotation.gtf.gz"):
            assert (restored / name).read_bytes() == (reference / name).read_bytes()
        print(f"{version} verified, exported, imported and restored the same reference bytes.")

    bundle_lock = portable / lock.name
    assert not (portable / ".kira-bm").exists()
    command = [sys.executable, preparer, bundle_lock, key, root / "readback", "--portable-bundle"]
    run(root, command)
    assert sorted(p.name for p in expected.iterdir()) == sorted(p.name for p in (root / "readback").iterdir())
    for item in expected.iterdir():
        assert item.read_bytes() == (root / "readback" / item.name).read_bytes(), item

    snapshot = bundle_lock.read_bytes()
    initial["entries"][key]["resolved_path"] = f".kira-bm/ensembl/../{species}"
    bundle_lock.write_text(json.dumps(initial))
    rejected = root / "rejected"
    command[-2] = rejected
    run(root, command, reject="Invalid Ensembl path")
    assert not rejected.exists()
    bundle_lock.write_bytes(snapshot)

    artifact.rename(artifact.with_name("renamed"))
    artifact.symlink_to(reference, target_is_directory=True)
    run(root, command, reject="Symbolic link")
    assert not rejected.exists()
    artifact.unlink()
    artifact.with_name("renamed").rename(artifact)

    (artifact / "genome.fa.gz").write_bytes(gzip.compress(b">chr2\nAAaC\n>chr1\nACTGGTAA\n"))
    run(root, command, reject="differs from the kira-bm lock")
    assert not rejected.exists()
    print("Portable and project outputs agree byte-for-byte. Invalid paths and changed bytes fail.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kira-bm", type=Path, help="Run the actual bundle exporter and importer")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        check(Path(directory), args.kira_bm.resolve(strict=True) if args.kira_bm else None)
