"""Fast certificate regression tests, with no compiler required."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class CertificateTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.source = self.work / "input.json"
        self.entries = json.loads((ROOT / "sr8" / "partitions.json").read_text())

    def run_lower(self, entries):
        if entries is not None:
            self.source.write_text(json.dumps(entries))
        return subprocess.run([sys.executable, ROOT / "verify.py", "--lower-only",
                               "--lower-file", self.source, "--work", self.work],
                              capture_output=True, text=True)

    def test_two_witnesses(self):
        result = self.run_lower(self.entries)
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads((self.work / "lower-report.json").read_text())
        self.assertEqual({key: w["lower_bound"] for key, w in report.items()}, {"A": 83, "B": 83})

    def test_missing_or_empty(self):
        for data in (None, {}):
            with self.subTest(data=data):
                self.assertNotEqual(self.run_lower(data).returncode, 0)

    def test_invalid_hash(self):
        self.entries["B"]["partition_sha256"] = "0" * 64
        self.assertIn("partition hash mismatch", self.run_lower(self.entries).stderr)

    def test_non_integer(self):
        self.entries["A"]["parts"][0][0] = True
        self.assertIn("non-integer point", self.run_lower(self.entries).stderr)

    def test_repeated_sum_including_a_double(self):
        # 1 + 3 = 2 + 2. The partition is complete, but the class is invalid.
        result = self.run_lower({"bad": {"n": 3, "k": 1, "parts": [[1, 2, 3]]}})
        self.assertIn("non-Sidon part", result.stderr)

    def test_missing_point(self):
        self.entries["A"]["parts"][0].pop()
        self.assertIn("invalid partition", self.run_lower(self.entries).stderr)


if __name__ == "__main__":
    unittest.main()
