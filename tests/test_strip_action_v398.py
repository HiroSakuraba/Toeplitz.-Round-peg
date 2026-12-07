from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from angular_windows_v328_v330 import pi_enclosure
from global_controls_v397 import chamber
from strip_action_v398 import analyze, strip_enclosure


class StripBound(unittest.TestCase):
    def test_axis_swap_and_dilation(self):
        base = strip_enclosure(9,3)
        self.assertEqual(base, strip_enclosure(3,9))
        self.assertEqual(tuple(4*x for x in base), strip_enclosure(18,6))

    def test_square_box(self):
        lo,hi = strip_enclosure(2,2)
        a,b = pi_enclosure(20)
        self.assertLess(lo,a)
        self.assertGreater(hi,b)

    def test_one_chamber_complete(self):
        row = analyze(chamber(1))
        self.assertEqual(len(row["squares"]), 5)
        allowed = [s for s in row["squares"] if s["allowed"]]
        self.assertEqual(len(allowed), 1)
        self.assertTrue(29**2 < Q(allowed[0]["side_squared"]) < 30**2)
        self.assertEqual(row["charts"], 40392)

    def test_bad_rectangle(self):
        with self.assertRaises(ValueError):
            strip_enclosure(4,0)
