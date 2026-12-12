from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))

from central_strip_v414 import certify
from spacing_v413 import spacing


def notch(width, floor):
    a, b = 50 - width / 2, 50 + width / 2
    return [(0, 0), (100, 0), (100, 100), (b, 100),
            (b, floor), (a, floor), (a, 100), (0, 100)]


class CentralStrip(unittest.TestCase):
    def test_degenerating_notches(self):
        for width, floor in product((Q(4), Q(1, 10**8)), (Q(50), Q(1, 10**9))):
            polygon = notch(width, floor)
            self.assertEqual(spacing(polygon), min(width, floor))
            for loop in (polygon, polygon[::-1], polygon[4:] + polygon[:4]):
                result = certify(loop, 100, 48, 52, error=2, ratio="3/2")
                self.assertEqual(result["square_side_squared"], "4608")
                self.assertEqual(result["paired_short_side_squared"], "36864/13")
                x, y = map(Q, result["reference_cut"])
                self.assertTrue(48 <= x <= 52 and 40 < y < 60)

    def test_separate_square_and_pair(self):
        square_only = {"square_side_squared": "4608"}
        for loop in (notch(Q(4), 60), notch(Q(4), 98), notch(Q(4), 50)[:3] + [(0, 100)]):
            self.assertEqual(certify(loop, 100, 48, 52, error=2, ratio="3/2"), square_only)
        self.assertEqual(certify(notch(Q(4), 10), 100, 48, 52, error=2, ratio=2), square_only)

    def test_escape_and_empty_cell(self):
        # All vertices are supported, but the oblique edge cuts a cell.
        self.assertIsNone(certify([(0, 0), (100, 0), (100, 100), (50, 50), (0, 100)],
                                  100, 48, 52))
        self.assertIsNone(certify([(0, 0), (50, 0), (50, 100), (0, 100)], 100, 48, 52))
        self.assertIsNone(certify(notch(Q(2), 50), 100, 48, 52, thickness=16))

    def test_gap_on_lattice(self):
        # Enumerate placements by their bottom vertex and first side.
        size, e, a, b, limit = 16, 1, 6, 10, Q(6, 5)
        floor = size - 2 * e
        cutoff = limit * (max(b, size - a) + limit * e)
        self.assertLess(cutoff, floor)
        for k in (limit, 1, 1 / limit):
            for u, v in product(range(17), repeat=2):
                width, height = u + k*v, v + k*u
                if max(width, height) <= cutoff or max(width, height) > size:
                    continue
                for x, y in product(range(int(size-width)+1), range(int(size-height)+1)):
                    points = [(x+k*v, y), (x+width, y+v), (x+u, y+height), (x, y+k*u)]
                    if all(a <= i <= b or min(i, j, size-i, size-j) <= e for i, j in points):
                        self.assertGreaterEqual(max(width, height), floor)
                        self.assertFalse(any(a <= i <= b and size-floor/limit < j < floor/limit
                                             for i, j in points))


class SignedCounts(unittest.TestCase):
    def test_tilted_notch(self):
        from paired_census_v415 import UNITS, VERTICES, census
        from polygon_orbit_census_v223 import dot, sub

        reference = notch(Q(2, 5), Q(4, 5))
        self.assertIn("paired_short_side_squared",
                      certify(reference, 100, 48, 52, error=2, ratio="3/2"))
        for (x, y), (u, v) in zip(VERTICES[1:], reference[4:] + reference[:4], strict=True):
            self.assertLessEqual(max(abs(Q(x, UNITS)-u), abs(Q(y, UNITS)-v)), 2)
        self.assertEqual(tuple(2*z for z in VERTICES[0]),
                         tuple(x+y for x, y in zip(VERTICES[1], VERTICES[-1])))

        for k in (Q(2, 3), Q(9, 10), Q(1), Q(10, 9), Q(3, 2)):
            rows = list(census(k))
            self.assertEqual(len(rows), 3 if k > 1 else 1)
            self.assertEqual(sum(sign for sign, _ in rows), 1)
            for _, (a, b, c, d) in rows:
                u, v = sub(b, a), sub(d, a)
                self.assertEqual(sub(c, b), v)
                self.assertEqual((v.x, v.y), (-k*u.y, k*u.x))
                self.assertGreaterEqual(dot(sub(c, a), sub(c, a)), (96 * UNITS)**2)
