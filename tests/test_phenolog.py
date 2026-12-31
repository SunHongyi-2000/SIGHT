"""Synthetic tests. No access to benchmark data is required."""

import csv
import gzip
import json
import tempfile
import unittest
from pathlib import Path

from analysis.phenolog import aggregate, analyze, score, significant_terms, upper_tail


class EnrichmentTests(unittest.TestCase):
    def test_exact_tail(self):
        self.assertAlmostEqual(upper_tail(10, 3, 2, 1), 24 / 45)
        self.assertAlmostEqual(upper_tail(10, 3, 2, 2), 3 / 45)
        self.assertEqual(upper_tail(10, 9, 8, 7), 1)
        self.assertEqual(upper_tail(10, 3, 2, 3), 0)
        self.assertEqual(upper_tail(10, 3, 0, 0), 1)
        with self.assertRaises(ValueError):
            upper_tail(10, 12, 1, 1)

    def test_overlapping_orthologs(self):
        links = {"A": {"1", "2"}, "B": {"2", "3"}}
        result = score(["B", "A", "C"], links, {"2"}, 10, 2)
        self.assertEqual((result["k"], result["n"]), (1, 3))
        self.assertEqual(result["contributors"], "B A")
        self.assertEqual(result["mapped_humans"], 2)
        self.assertAlmostEqual(result["adjusted_p"], 0.6)

    def test_votes_and_cutoffs(self):
        runs = [["A", "C", "B"], ["B", "C", "A"]]
        pos = {"B": 0, "A": 1, "C": 2}
        self.assertEqual(aggregate(runs, pos, 1), ["B"])
        self.assertEqual(aggregate(runs, pos, 2), ["C", "B"])
        with self.assertRaises(ValueError):
            aggregate([["A", "A"]], pos, 2)

    def test_all_terms_count_for_adjustment(self):
        # One hit in a one-gene list has raw P = 1/30 and adjusted P = 2/30.
        terms = {"mp1": {"x"}, "mp2": {"y"}}
        links = {"A": {"x"}}
        self.assertEqual(significant_terms(["A"], links, {"x": ["mp1"]}, terms, 30), set())

    def test_pipeline(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder / "mouse_genes.txt").write_text("".join(f"{i}\n" for i in range(100)))
            (folder / "ortholog.tsv").write_text("A\t1\nB\t2\n")
            (folder / "annotations.tsv").write_text("m1\t1\nm2\t3\n")
            data = {
                "trait": "example",
                "MAGMA": ["B", "A"],
                "SIGHT": [["A"], ["A"]],
                "H1": [["B"], ["B"]],
                "H2": [["B"], ["B"]],
            }
            with gzip.open(folder / "rankings.jsonl.gz", "wt") as f:
                print(json.dumps(data), file=f)
            result = analyze(folder, folder / "out", cutoff=1)
            self.assertEqual(result["sight_only"], 1)
            with (folder / "out" / "pairs.tsv").open() as f:
                pairs = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(pairs), 4)
            self.assertEqual([r["method"] for r in pairs], ["SIGHT", "MAGMA", "H1", "H2"])
            self.assertAlmostEqual(float(pairs[0]["adjusted_p"]), 0.02)
            self.assertEqual(float(pairs[1]["adjusted_p"]), 1.0)
            self.assertFalse((folder / "out" / "supplementary_table_s7.tsv").exists())

    def test_obesity_contributor_ranks(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder / "mouse_genes.txt").write_text("1\n2\n")
            (folder / "ortholog.tsv").write_text("A\t1\nB\t1\nC\t2\n")
            (folder / "annotations.tsv").write_text("MP:0002739\t1\n")
            data = {
                "trait": "E66",
                "MAGMA": ["C", "B", "A"],
                "SIGHT": [["A", "B"]],
                "H1": [["C", "A"]],
                "H2": [["B", "C"]],
            }
            with gzip.open(folder / "rankings.jsonl.gz", "wt") as f:
                print(json.dumps(data), file=f)
            analyze(folder, folder / "out", cutoff=2)
            with (folder / "out" / "supplementary_table_s7.tsv").open() as f:
                rows = list(csv.reader(f, delimiter="\t"))
            self.assertEqual(rows[0], ["gene", "SIGHT_rank", "H1_rank", "H2_rank", "MAGMA_rank"])
            self.assertEqual(rows[1:], [["B", "1", "", "2", "2"], ["A", "2", "2", "", "3"]])


if __name__ == "__main__":
    unittest.main()
