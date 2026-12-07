from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from big_peg_eleven_v401 import V247_J_LOWER, certify


class BigPegElevenV401Tests(unittest.TestCase):
    def test_exact_certificate_beats_v247(self):
        res = certify(run_v223=True)
        self.assertTrue(res["strictly_beats_v247"])
        self.assertEqual(res["edge_assignment"], [2, 5, 6, 7])
        self.assertEqual(res["v243_charts"], 29282)
        self.assertEqual(res["v223_census"]["orbits"], 1)
        self.assertEqual(res["v223_census"]["singular_charts"], 0)
        self.assertFalse(res["v223_census"]["has_polygon_vertex"])
        self.assertLess(Q(res["J_squared_upper"]), V247_J_LOWER * V247_J_LOWER)
        self.assertLess(Q(res["J_squared_upper"]), Q(14036, 10000) ** 2)


if __name__ == "__main__":
    unittest.main()
