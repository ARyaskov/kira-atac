#!/usr/bin/env python3
"""Verify isolation using an installed Linux shell image and the public launcher."""
import argparse
import io
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

from run_isolated import unpack


def check(image, root):
    root.chmod(0o755)
    source = root / "inputs"
    source.mkdir()
    (source / "test").write_text("data\n")
    target = root / "result"

    def attempt(script, success=False):
        cmd = [sys.executable, str(Path(__file__).with_name("run_isolated.py")),
               "--image", image, "--input", str(source), "--output", str(target),
               "--memory-bytes", str(64 << 20), "--work-bytes", str(8 << 20),
               "--", "/bin/sh", "-ec", script]
        run = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
        assert (run.returncode == 0) == success, run.stderr
        assert target.exists() == success
        return run.stderr

    assert "No space left" in attempt(
        'dd if=/dev/zero of="$TMPDIR/a" bs=1M count=5 && '
        'sh -ec "dd if=/dev/zero of=result/b bs=1M count=5"')
    # Consume anonymous memory in a descendant, ignoring the child failure.
    # The cgroup event check must still withhold the plausible output.
    oom = attempt("""echo incomplete >result/out
        sh -c 'v=$(head -c 100000000 /dev/zero | tr "\\000" x)' || :
        grep '^oom_kill [1-9]' /sys/fs/cgroup/memory.events >&2""")
    assert "Child exceeded cgroup memory" in oom, oom
    assert "regular output files" in attempt("ln -s /input/test result/link")
    attempt("echo partial >result/data; exit 17")
    attempt("if touch /input/new || touch /tmp/new; then exit 1; fi; mkdir result/sub && "
            "cp /input/test result/sub/data", success=True)
    assert (target / "sub/data").read_text() == "data\n"
    for name in ["../outside", "/outside", "safe"]:
        stream = io.BytesIO()
        with tarfile.open(mode="w", fileobj=stream) as archive:
            info = tarfile.TarInfo(name)
            info.size = 2
            archive.addfile(info, io.BytesIO(b"12"))
        stream.seek(0)
        try:
            unpack(stream, target, 1 if name == "safe" else 3)
        except ValueError:
            continue
        raise AssertionError("Malformed output accepted")
    print("Verified isolation, bounded publication and archive rejection")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("image")
    with tempfile.TemporaryDirectory() as work:
        check(parser.parse_args().image, Path(work))
