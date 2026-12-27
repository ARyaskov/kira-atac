#!/usr/bin/env python3
"""Run a trusted Linux command with cgroup v2 and a shared tmpfs budget."""
import argparse
import json
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import tarfile
import tempfile


# Input arguments remain positional shell parameters. Only the archive reaches stdout.
ENTRY = r"""
set -eu
test "$(cat /sys/fs/cgroup/memory.max)" = "$MEMORY_LIMIT"
test "$(cat /sys/fs/cgroup/memory.swap.max)" = 0
test "$(stat -f -c %T /work)" = tmpfs
test "$(( $(stat -f -c %S /work) * $(stat -f -c %b /work) ))" -le "$WORK_LIMIT"
awk '$5=="/" && $6 ~ /^ro,/ {root=1} $5=="/input" && $6 ~ /^ro,/ {input=1}
     END {exit !(root && input)}' /proc/self/mountinfo
mkdir /work/tmp /work/result
"$@" >&2
grep -qx 'oom_kill 0' /sys/fs/cgroup/memory.events || {
    echo 'Child exceeded cgroup memory' >&2
    exit 1
}
tar -C /work/result -cf - .
"""


def unpack(stream, target, limit):
    """Accept only directories and regular files under a fresh private directory."""
    total = files = 0
    with tarfile.open(fileobj=stream, mode="r|") as archive:
        for member in archive:
            path = PurePosixPath(member.name)
            if path.is_absolute() or ".." in path.parts or "\\" in member.name:
                raise ValueError("Unsafe output path")
            dest = target.joinpath(*path.parts)
            if member.isdir():
                dest.mkdir(parents=True, exist_ok=True)
                continue
            if not member.isreg() or member.size < 0 or member.issparse():
                raise ValueError("Only regular output files are allowed")
            total += member.size
            if total > limit:
                raise ValueError("Result exceeds the scratch limit")
            dest.parent.mkdir(parents=True, exist_ok=True)
            with archive.extractfile(member) as source, dest.open("xb") as output:
                shutil.copyfileobj(source, output)
            files += 1
    if not files:
        raise ValueError("No result files produced")


def run(image, source, output, memory, work, command):
    if not command or not command[0].startswith("/"):
        raise ValueError("Supply an absolute executable path in the image")
    if min(memory, work) <= 0 or memory % 4096 or work % 4096:
        raise ValueError("Budgets must be positive multiples of 4096 bytes")
    source = source.resolve(strict=True)
    if not source.is_dir() or "," in str(source) or '"' in str(source):
        raise ValueError("Expected a bindable input directory")
    if output.exists() or output.is_symlink():
        raise FileExistsError(output)
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._:/@-]*", image):
        raise ValueError("Invalid local image name")
    meta = json.loads(subprocess.check_output(["docker", "image", "inspect", image]))[0]
    if meta["Os"] != "linux" or meta["Config"].get("Volumes"):
        raise ValueError("Require a Linux image without declared writable volumes")
    cmd = ["docker", "run", "--pull=never", "--rm", "--read-only", "--network=none",
           "--ipc=none", "--cap-drop=ALL", "--security-opt=no-new-privileges",
           "--user=65534:65534", "--pids-limit=256", "--cgroupns=private",
           "--memory", str(memory), "--memory-swap", str(memory),
           "--mount", f"type=bind,src={source},dst=/input,readonly,bind-recursive=disabled",
           "--tmpfs", f"/work:rw,nosuid,nodev,noexec,mode=1777,size={work}",
           "-w", "/work", "-e", "TMPDIR=/work/tmp", "-e", "HOME=/work/tmp",
           "-e", f"MEMORY_LIMIT={memory}", "-e", f"WORK_LIMIT={work}",
           "--entrypoint", "/bin/sh", meta["Id"], "-ec", ENTRY, "isolated", *command]
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "stage"
        stage.mkdir()
        with subprocess.Popen(cmd, stdout=subprocess.PIPE) as proc:
            try:
                unpack(proc.stdout, stage, work)
                while proc.stdout.read(65536):
                    pass
            finally:
                proc.stdout.close()
            if proc.wait():
                raise RuntimeError(f"Container failed with status {proc.returncode}")
        if output.exists() or output.is_symlink():
            raise FileExistsError(output)
        stage.rename(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--image", required=True)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--memory-bytes", type=int, required=True)
    parser.add_argument("--work-bytes", type=int, required=True)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    try:
        run(args.image, args.input, args.output, args.memory_bytes, args.work_bytes,
            args.command[1:] if args.command[:1] == ["--"] else args.command)
    except (ValueError, OSError, RuntimeError, subprocess.CalledProcessError, tarfile.TarError) as exc:
        parser.exit(1, f"Isolation failed: {exc}\n")
