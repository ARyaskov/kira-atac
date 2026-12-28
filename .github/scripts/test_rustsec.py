"""Exercise the audit policy without a network or registry token."""

import unittest

from rustsec import evaluate


class AuditPolicy(unittest.TestCase):
    def setUp(self):
        self.warning = {
            "kind": "unsound", "package": {"name": "lru", "version": "0.16.4"},
            "advisory": {"id": "RUSTSEC-2026-0253", "aliases": [],
                         "informational": "unsound", "package": "lru"},
        }
        self.report = {
            "settings": {"ignore": []}, "database": {"advisory-count": 1},
            "vulnerabilities": {"found": False, "count": 0, "list": []},
            "warnings": {"unsound": [self.warning]},
        }
        self.packages = [
            {"name": "zarrs", "version": "0.23.15", "dependencies": ["lru"]},
            {"name": "zarrs_filesystem", "version": "0.3.15", "dependencies": ["lru"]},
            {"name": "zarrs_storage", "version": "0.4.6"},
            {"name": "zarrs_chunk_grid", "version": "0.5.2"},
        ]

    def test_reviewed_warning(self):
        evaluate(self.report, self.packages)

    def test_new_zarr_caller_version_requires_review(self):
        self.packages[0]["version"] = "0.23.16"
        with self.assertRaisesRegex(ValueError, "Unreviewed RustSec warning"):
            evaluate(self.report, self.packages)

    def test_vulnerabilities_always_block(self):
        self.report["vulnerabilities"]["found"] = True
        with self.assertRaises(ValueError):
            evaluate(self.report, self.packages)

    def test_cve_or_new_advisory_blocks(self):
        for change in ({"aliases": ["CVE-2026-0001"]}, {"id": "RUSTSEC-2026-0001", "aliases": []}):
            self.warning["advisory"].update(change)
            with self.assertRaises(ValueError):
                evaluate(self.report, self.packages)

    def test_changed_graph_or_version_blocks(self):
        for packages in (self.packages[:-1], self.packages + [
                {"name": "another", "version": "1.0.0", "dependencies": ["lru 0.16.4"]}]):
            with self.assertRaises(ValueError):
                evaluate(self.report, packages)
        self.warning["package"]["version"] = "0.16.5"
        with self.assertRaises(ValueError):
            evaluate(self.report, self.packages)


if __name__ == "__main__":
    unittest.main()
