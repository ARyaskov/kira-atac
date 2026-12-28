"""Check the native and explicit-target release paths on tiny binary fixtures."""

import hashlib
from pathlib import Path
from contextlib import chdir
import sys
import tarfile
from tempfile import TemporaryDirectory
import unittest
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import package_release


class Archives(unittest.TestCase):
    def test_native_and_cross_archives(self):
        with TemporaryDirectory() as root, chdir(root):
            for name in ("LICENSE", "README.md", "SECURITY.md"):
                Path(name).write_text("fixture")
            for native, target, suffix, reader in (
                (True, "aarch64-apple-darwin", "", tarfile.open),
                (False, "x86_64-pc-windows-msvc", ".exe", zipfile.ZipFile),
            ):
                name = "kira-atac" + suffix
                binary = Path("target", "" if native else target, "release", name)
                binary.parent.mkdir(parents=True)
                binary.write_bytes(b"executable")
                package_release.package_binary(target, suffix, "0.1.0", Path("dist"), native=native)
                path = Path("dist") / ("kira-atac-v0.1.0-" + target + (".zip" if suffix else ".tar.gz"))
                with reader(path) as archive:
                    data = archive.read(name) if suffix else archive.extractfile(name).read()
                    self.assertEqual(data, b"executable")
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
                self.assertEqual(Path(str(path) + ".sha256").read_bytes(),
                                 f"{digest}  {path.name}\n".encode())


if __name__ == "__main__":
    unittest.main()
