import csv
from fractions import Fraction as Q
from io import StringIO
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from polygon_orbit_census_v223 import _side_sq, pt
from strip_square_v406 import band_span, certify, grid_witness, write_report
from terrain_component_degree_v337 import GLUED, TERRAIN, chart_cells


class StripSquare(unittest.TestCase):
    def test_L_including_equal_band_width(self):
        for e in (0, Q(1, 32), Q(1, 8), Q(1, 4)):
            row = certify(TERRAIN, (0, 0, 2), Q(3, 4), e)
            self.assertEqual(row["span"], 1)
            self.assertEqual(row["side_squared_floor"], 2*(1-e)**2)
        self.assertIsNone(certify(TERRAIN, (0, 0, 2), Q(3, 4), Q(251, 1000)))

    def test_inset_and_shear_with_independent_exhaustion(self):
        for error in (Q(1, 16), Q(1, 4)):
            for n in (2, 20, 200):
                delta = error*(1-Q(1, n))
                t = (error-delta)/7
                drawn = []
                for x, y in TERRAIN:
                    h = y-delta if y == 7 else (1-delta)*y
                    X, Y = delta+(1-delta)*x+t*h, delta+h
                    self.assertLessEqual(max(abs(X-x), abs(Y-y)), error)
                    drawn.append((X, Y))
                largest = max(_side_sq(q) for _, cell in chart_cells(drawn) for q in cell)
                self.assertEqual(largest, 2*(1-delta)**2)

    def test_narrow_band_can_widen_again(self):
        cap = [(0, 0), (4, 0), (4, 4), (3, 4), (3, 8), (4, 8),
               (4, 30), (0, 30), (0, 8), (1, 8), (1, 4), (0, 4)]
        row = certify(cap, (0, 0, 4), Q(3, 2), Q(1, 2))
        self.assertEqual(row["band"], (Q(9, 2), Q(15, 2)))
        self.assertEqual(row["side_squared_floor"], Q(9, 2))
        # Lower the wide ledge to touch the closed band at its upper endpoint.
        lowered = [(x, Q(15, 2) if y == 8 else y) for x, y in cap]
        self.assertIsNone(certify(lowered, (0, 0, 4), Q(3, 2), Q(1, 2)))

    def test_oblique_clipping_and_zero_thickness(self):
        triangle = [pt(0, 0), pt(6, 0), pt(3, 9)]
        self.assertEqual(band_span(triangle, 1, 2), Q(16, 3))
        self.assertEqual(band_span(triangle, 3, 3), 4)
        self.assertEqual(band_span(triangle, 9, 10), 0)
        self.assertIsNone(band_span(triangle, 10, 11))
        self.assertIsNone(certify([(0, 0), (4, 0), (4, 4), (0, 4)],
                                  (0, 0, 4), 1)["span"])

    def test_fail_closed(self):
        # The center is inside, but a notch enters the proposed open core.
        notch = [(0, 0), (4, 0), (4, 4), (2, 4), (1, 3), (0, 4)]
        self.assertIsNone(certify(notch, (0, 0, 4), 1))
        self.assertIsNone(certify(TERRAIN, (0, 0, 2), 0))
        self.assertIsNone(certify(TERRAIN, (0, 0, 2), 1, Q(1, 3)))
        with self.assertRaises(ValueError):
            certify(TERRAIN, (0, 0, 2), 1, -1)
        with self.assertRaises(ValueError):
            certify([(0, 0), (4, 4), (0, 4), (4, 0)], (0, 0, 1), 1)

    def test_turns_and_glued_shape(self):
        rotated = [(y+5, -x-3) for x, y in TERRAIN]
        turn, x, y, row = grid_witness(rotated, 2)
        self.assertEqual((turn, x, y), (1, 3, 5))
        self.assertEqual(row["side_squared_floor"], Q(225, 128))
        self.assertEqual(certify(GLUED, (0, 0, 7), Q(3, 4), Q(1, 4))["side_squared_floor"],
                         Q(169, 8))

    def test_replay_and_annulus_comparison(self):
        stream = StringIO()
        write_report(stream)
        self.assertEqual(stream.getvalue(), (ROOT / "results/v406/strip-frames.csv").read_text())
        rows = list(csv.DictReader(StringIO(stream.getvalue())))
        with (ROOT / "results/v342/square-frames.csv").open() as f:
            previous = {(r["kind"], r["seed"]): r for r in csv.DictReader(f)}
        self.assertEqual(len(rows), 476)
        for kind, successes, new in (("terrain", 101, 30), ("union", 15, 8)):
            passed = [r for r in rows if r["kind"] == kind and r["cut"]]
            self.assertEqual(len(passed), successes)
            self.assertEqual(sum(previous[kind, r["seed"]]["at_target"] == "none"
                                 for r in passed), new)


if __name__ == "__main__":
    unittest.main()
