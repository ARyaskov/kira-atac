"""Test the crates.io publication decision without credentials or network access."""

from contextlib import chdir
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from check_release import is_available, main, release_version


class ReleaseCheck(unittest.TestCase):
    def test_both_tag_spellings_identify_the_same_version(self):
        package = {"name": "kira-atac", "version": "0.1.0"}
        for tag in ("0.1.0", "v0.1.0"):
            self.assertEqual(release_version(package, tag), "0.1.0")
        for tag in ("v0.1.1", "v0.1.0-rc.1", "main", "refs/tags/v0.1.0"):
            with self.assertRaises(ValueError):
                release_version(package, tag)
        with self.assertRaises(ValueError):
            release_version(dict(package, name="another"), "v0.1.0")
        with self.assertRaises(ValueError):
            release_version(dict(package, version="0.1.0-rc.1"), "v0.1.0-rc.1")

    def test_existing_versions_are_reserved_even_when_yanked(self):
        for yanked in (True, False):
            row = json.dumps({"name": "kira-atac", "vers": "0.1.0", "yanked": yanked})
            self.assertFalse(is_available(row, "0.1.0"))
            self.assertTrue(is_available(row, "0.1.1"))

    def test_invalid_index_never_authorizes_publication(self):
        for index in ("", "not JSON", "{}", '["0.1.0"]', '{"name":"another","vers":"0.1.0"}'):
            with self.assertRaises(ValueError):
                is_available(index, "0.1.1")

    def run_check(self, expected, responses):
        with TemporaryDirectory() as tmp, chdir(tmp):
            Path("source").mkdir()
            Path("source/Cargo.toml").write_text('[package]\nname="kira-atac"\nversion="0.1.0"\n')
            env = {"RELEASE_TAG": "0.1.0", "GITHUB_OUTPUT": "outputs", "EXPECTED_REVISION": expected}
            with patch.dict(os.environ, env), patch("check_release.subprocess.check_output",
                                                   side_effect=responses):
                main()
            return dict(line.split("=", 1) for line in Path("outputs").read_text().splitlines())

    def test_manual_dispatch_and_recheck_after_a_parallel_upload(self):
        revision = "a" * 64
        available = self.run_check("", [revision, b'{"name":"kira-atac","vers":"0.0.9"}'])
        self.assertEqual(available, {"version": "0.1.0", "revision": revision, "available": "true"})
        repeated = self.run_check(revision, [revision, revision, b'{"name":"kira-atac","vers":"0.1.0"}'])
        self.assertEqual(repeated["available"], "false")

    def test_revision_mismatch_and_transport_failure_stop_the_job(self):
        with self.assertRaisesRegex(ValueError, "event commit"):
            self.run_check("abc", ["moved", "abc"])
        with self.assertRaises(subprocess.CalledProcessError):
            self.run_check("", ["abc", subprocess.CalledProcessError(22, "curl")])


if __name__ == "__main__":
    unittest.main()
