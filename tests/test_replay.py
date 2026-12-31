"""Lightweight checks for the aggregate-only distribution."""

import csv
from pathlib import Path
import hashlib
import unittest
from tempfile import TemporaryDirectory

from analysis.benchmark import control_design
from plots import metrics

ROOT = Path(__file__).resolve().parents[1]


class ReleaseTests(unittest.TestCase):
    def test_checksums(self):
        paths = set()
        for line in (ROOT / "counts.sha256").read_text().splitlines():
            expected, name = line.split()
            self.assertEqual(hashlib.sha256((ROOT / name).read_bytes()).hexdigest(), expected)
            paths.add(ROOT / name)
        self.assertEqual(
            paths,
            set((ROOT / "plots/data").glob("*.csv"))
            | set((ROOT / "counts").glob("*.csv"))
            | {ROOT / "docs/training_comparison.csv"},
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

    def test_control_cutoffs(self):
        old = [{"k": "100", "hits": "5"}]
        expanded = list(control_design(old))
        self.assertEqual(
            {r["k"]: r["hits"] for r in expanded}, {"50": None, "100": "5", "200": None}
        )
        self.assertEqual(list(control_design(expanded)), expanded)

    def test_supplementary_sources_and_pair_direction(self):
        source = ROOT / "plots/data"
        with TemporaryDirectory() as tmp:
            dest = Path(tmp)
            refs, hits, *_ = metrics.benchmark(source, dest)
            comp, *_ = metrics.ablation_tables(source, dest, refs, hits)
            with self.assertRaisesRegex(ValueError, "Missing controls"):
                metrics.supplementary_tables(source, dest, refs, hits, comp)
            s4, s5, _ = metrics.supplementary_tables(
                source, dest, refs, hits, comp, ROOT / "docs/training_comparison.csv"
            )
            self.assertEqual(len(s4), 84)
            self.assertEqual(sum(r["source"] == "archived_mean" for r in s4), 24)
            self.assertTrue(all(r["source"] == "phenotype_hits" for r in s4 if r["top_k"] == 100))
            self.assertEqual(len(s5), 6)
            for row in s5:
                for prefix in ("remove_walk_ppi", "remove_rwr"):
                    self.assertEqual(
                        sum(row[f"{prefix}_{x}"] for x in ("lower", "equal", "higher")), 58
                    )
                if row["top_k"] == 50:
                    self.assertEqual(row["remove_rwr_equal"], 58)
            self.assertEqual(s5[0]["remove_walk_ppi_lower"], 27)
            self.assertEqual(s5[0]["remove_walk_ppi_higher"], 13)
