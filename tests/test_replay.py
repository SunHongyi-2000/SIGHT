"""Lightweight checks for the aggregate-only distribution."""

import csv
from pathlib import Path
import hashlib
import unittest

ROOT = Path(__file__).resolve().parents[1]


class ReleaseTests(unittest.TestCase):
    def test_checksums(self):
        paths = set()
        for line in (ROOT / "counts.sha256").read_text().splitlines():
            expected, name = line.split()
            self.assertEqual(hashlib.sha256((ROOT / name).read_bytes()).hexdigest(), expected)
            paths.add(ROOT / name)
        self.assertEqual(
            paths, set((ROOT / "plots/data").glob("*.csv")) | set((ROOT / "counts").glob("*.csv"))
        )

    def test_coverage(self):
        def keys(name):
            with (ROOT / name).open(encoding="utf-8-sig") as src:
                return set(r["trait"] for r in csv.DictReader(src))

        traits = keys("counts/traits.csv")
        self.assertEqual(len(traits), 58)
        for f in [
            "counts/mapped.csv",
            "plots/data/benchmark.csv",
            "plots/data/ablations.csv",
            "plots/data/runs.csv",
            "plots/data/controls.csv",
            "plots/data/sensitivity.csv",
        ]:
            self.assertEqual(keys(f), traits)
