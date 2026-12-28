"""Regressions for the release job. No credentials or network required."""

import hashlib
import io
import json
import subprocess
import unittest
from unittest.mock import patch
from urllib.error import HTTPError

from release_status import check_tag, registry_status


def entry(**fields):
    return json.dumps({"name": "kira-atac", "vers": "0.1.0", "yanked": False,
                       "cksum": hashlib.sha256(b"archive").hexdigest(), **fields}).encode()


class ReleaseStatus(unittest.TestCase):
    @patch("release_status.fetch")
    def test_first_publish_and_transport_errors(self, fetch):
        fetch.side_effect = HTTPError("index", 404, "Not Found", None, io.BytesIO())
        self.assertEqual(registry_status("0.1.0"), "bootstrap")
        fetch.side_effect = HTTPError("index", 503, "Unavailable", None, io.BytesIO())
        with self.assertRaises(HTTPError):
            registry_status("0.1.0")

    @patch("release_status.fetch")
    def test_available_and_invalid_indexes(self, fetch):
        fetch.return_value = entry()
        self.assertEqual(registry_status("0.1.1"), "available")
        for data in (b"", b"bad", entry(yanked=True), entry(cksum="x"),
                     entry(name="another"), entry() + b"\n" + entry()):
            fetch.return_value = data
            with self.assertRaises(ValueError):
                registry_status("0.1.0")

    @patch("release_status.fetch", return_value=entry())
    @patch("release_status.subprocess.run")
    @patch("release_status.Path.read_bytes")
    def test_only_identical_archives_can_resume(self, read, package, fetch):
        read.return_value = b"archive"
        self.assertEqual(registry_status("0.1.0"), "published")
        self.assertTrue(package.call_args.kwargs["check"])
        read.return_value = b"changed"
        with self.assertRaisesRegex(ValueError, "checksum"):
            registry_status("0.1.0")

    @patch("release_status.git")
    def test_tag_version_and_ancestry(self, git):
        for tag in ("0.1.0", "v0.1.1", "v0.1.0-rc.1"):
            with self.assertRaises(ValueError):
                check_tag("0.1.0", tag, "abc")
        git.assert_not_called()
        git.side_effect = ["abc", "abc", "abc", ""]
        self.assertEqual(check_tag("0.1.0", "v0.1.0", "abc"), "abc")
        git.assert_called_with("merge-base", "--is-ancestor", "abc", "refs/remotes/origin/main")
        git.side_effect = ["abc", "abc", "moved"]
        with self.assertRaises(ValueError):
            check_tag("0.1.0", "v0.1.0", "abc")
        git.side_effect = ["abc", "abc", "abc", subprocess.CalledProcessError(1, "git")]
        with self.assertRaises(subprocess.CalledProcessError):
            check_tag("0.1.0", "v0.1.0", "abc")


if __name__ == "__main__":
    unittest.main()
