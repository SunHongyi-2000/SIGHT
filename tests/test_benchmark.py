import unittest
from analysis.benchmark import vote, scores


class RankingTests(unittest.TestCase):
    def test_vote_before_magma(self):
        order = {"A": 0, "B": 1, "C": 2}
        ranks = [["A", "C", "B"], ["B", "C", "A"]]
        self.assertEqual(vote(ranks, order, 2), ["C", "A"])
        self.assertEqual(vote(ranks, order, 1), ["A"])

    def test_concatenated_external_rankings(self):
        ranks = [["A", "A", "B"]]
        self.assertEqual(scores(vote(ranks, {}, 3), {"A"}), 2)

    def test_short_rankings(self):
        with self.assertRaises(ValueError):
            vote([["A"]], {"A": 0}, 2)
