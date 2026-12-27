"""Compare the versioned command manifest with public CLI help."""
import argparse
import json
from pathlib import Path
import re
import subprocess


def verify(binary, manifest):
    commands = json.loads(manifest.read_text())["commands"]

    def help_text(*args):
        return subprocess.check_output([binary, *args, "--help"], text=True)

    text = help_text().split("Commands:", 1)[1].split("Options:", 1)[0]
    actual = set(re.findall(r"^  ([a-z][a-z0-9-]+)\s+", text, re.M)) - {"help"}
    if not actual or actual != set(commands):
        raise ValueError(f"command names differ: {actual ^ set(commands)}")
    for name, info in commands.items():
        text = help_text(name)
        options = sorted(set(re.findall(r"^\s+(?:-\w, )?(--[\w-]+)", text, re.M)))
        if options != info["options"] or text.splitlines()[0] != info["description"]:
            raise ValueError(f"{name} description or options differ: {set(options) ^ set(info['options'])}")
    print(f"Verified {len(commands)} commands against CLI help")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--manifest", type=Path,
                        default=Path(__file__).resolve().parents[1] / "docs/compatibility.json")
    args = parser.parse_args()
    verify(args.binary.resolve(strict=True), args.manifest)
