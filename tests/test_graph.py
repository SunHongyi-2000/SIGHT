"""Regression tests for graph construction from normalized associations."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

try:
    import numpy as np
    from scipy import sparse
except ImportError:
    np = None
else:
    from training.build_graph import build, demo


@unittest.skipIf(np is None, "Graph tests require NumPy and SciPy")
class GraphTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.source = Path(temp.name)
        demo(self.source)
        self.out = self.source / "result"

    def test_graph(self):
        cfg = build(self.source, self.out)
        self.assertEqual(cfg["counts"], [205, 120, 11, 7])
        self.assertEqual(cfg["traits"], {"example0": 0, "example1": 1})
        self.assertEqual(cfg["edges"]["01"], 205)
        data = self.out / "data"
        self.assertEqual(sparse.load_npz(data / "union.npz").nnz, sum(cfg["edges"].values()))
        self.assertTrue((sparse.load_npz(data / "00.npz").diagonal() == 1).all())
        self.assertEqual(len((self.out / "metadata/gene_names.txt").read_text().splitlines()), 205)
        with self.assertRaises(FileExistsError):
            build(self.source, self.out)

    def test_weighted_diffusion(self):
        mat = self.source / "weighted.npz"
        sparse.save_npz(mat, sparse.diags([2.0] + [1.0] * 204))
        build(self.source, self.out, directed=True, rwr=mat)
        binary = sparse.load_npz(self.out / "data/00.npz")
        rank = sparse.load_npz(self.out / "data/rwr.npz")
        self.assertEqual(binary[0, 0], 1)
        self.assertEqual(rank[0, 0], 2)
        self.assertEqual(binary[0, 1], 1)
        self.assertEqual(binary[1, 0], 0)

    def test_removed_target(self):
        with self.assertRaisesRegex(ValueError, "isolated node T1"):
            build(self.source, self.out, p_threshold=1e-5)

    def test_bad_label(self):
        with (self.source / "orthology.tsv").open("a") as f:
            f.write("G0\tunknown\n")
        with self.assertRaisesRegex(ValueError, "unknown node"):
            build(self.source, self.out)


if __name__ == "__main__":
    unittest.main()
