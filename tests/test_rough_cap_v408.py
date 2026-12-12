from fractions import Fraction as Q
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

from rough_cap_v408 import CASES, floor2, redraw, reference, report


class RoughCap(unittest.TestCase):
    def test_exact_redraw_census(self):
        rows = report()
        self.assertEqual(rows, json.loads((ROOT / "results/v408/rough-caps.json").read_text()))
        self.assertEqual(len(rows), 6)
        for row in rows:
            e = Q(row["error"])
            self.assertLess(Q(row["paused_cost"]), e)
            self.assertEqual(Q(row["lower2"]), (8-2*e)**2/2)
            self.assertEqual(Q(row["largest2"]), (8-2*Q(row["delta"]))**2/2)
            self.assertGreater(Q(row["largest2"]), Q(row["lower2"]))

    def test_old_L_and_new_overhang_at_equality(self):
        self.assertEqual(floor2(2, [(2, 2), (2, 7), (1, 7), (1, 2)], Q(1,4)), Q(9,8))
        arc, e = CASES["overhang"]
        self.assertEqual(reference(8, arc)[1], 5)
        self.assertEqual(floor2(8, arc, e), Q(169,8))
        with self.assertRaises(ValueError):
            floor2(8, arc, e+Q(1,100))
        with self.assertRaises(ValueError):
            floor2(8, CASES["narrow"][0], Q(4,3))

    def test_folds_scaling_and_zero_height(self):
        arc = [(8, 8), (8, 20), (3, 20), (4, 17), (6, 18), (7, 9), (5, 8)]
        self.assertEqual(floor2(8, arc, Q(1,2)), Q(49,2))
        self.assertEqual(floor2(4, [(Q(x,2), Q(y,2)) for x,y in arc], Q(1,4)), Q(49,8))
        self.assertEqual(floor2(8, [(8, 8), (6, 8)], 1), 18)

    def test_fail_closed(self):
        for arc in ([], [(8, 8), (3, 8)], [(8, 8), (9, 10), (6, 8)],
                    [(8, 8), (2, 20), (5, 8)], [(8, 8), (6, 7), (5, 8)],
                    [(8, 8), (4, 15), (8, 16), (6, 8)]):
            with self.assertRaises(ValueError):
                reference(8, arc)
        with self.assertRaises(ValueError):
            redraw(8, CASES["narrow"][0], 1, 1)


if __name__ == "__main__":
    unittest.main()
