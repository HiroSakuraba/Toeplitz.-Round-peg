import csv
from fractions import Fraction as Q
from io import StringIO
from itertools import combinations, product
from math import gcd
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

from moving_centers_v409 import (
    center_segment, certify, nested_trace, runs, split_arms, switching_arms,
)
from pair_cut_v411 import search, write_report
from spacing_v413 import side_squared_floor, spacing
from terrain_replay_v341 import fixtures
from verify_pair_cuts_v411 import replay, verify

TABLE = ROOT / "results/v411/pair-cuts.csv"


class Excursions(unittest.TestCase):
    def test_circular_labels(self):
        self.assertEqual(runs([True, False, True, False, True]), [1, None, 0, None, 1])
        self.assertEqual(runs([True, True]), [0, 0])
        self.assertEqual(runs([False, False]), [None, None])

    def test_moving_center(self):
        left, right = (-Q(1, 5), 0), (Q(1, 5), 0)
        args = Q(3, 4), Q(1, 100), 32
        poly = switching_arms()
        self.assertEqual(center_segment(poly, left, right, *args), [[(0, 1)], [(2, 3)]])
        self.assertIsNone(center_segment(poly, left, left, *args))
        self.assertIsNone(center_segment(poly, left, right, 1, Q(1, 100)))

    def test_parent_exclusion(self):
        args = split_arms(), (0, 0), Q(99, 100), Q(1, 100), 16
        self.assertIsNone(certify(*args))
        self.assertEqual(nested_trace(*args), {
            "90": [(0, 1)], "135": [(0, 1)], "180": [(0, 1), (2, 3)],
            "225": [(2, 3)], "survivors": [],
        })
        self.assertIsNone(nested_trace(split_arms(), (0, 0), 1, Q(1, 100)))


class TwoPoint(unittest.TestCase):
    def test_search(self):
        stream = StringIO()
        write_report(stream)
        self.assertEqual(stream.getvalue(), TABLE.read_text())

    def test_independent_replay(self):
        self.assertEqual(replay(), ({"local": 407, "cut": 69}, 28180))

    def test_corrupt_witnesses(self):
        with TABLE.open() as stream:
            rows = csv.DictReader(stream)
            local, cut = next(rows), next(rows)
        cases = fixtures()
        *_, size, poly = next(cases)
        with self.assertRaisesRegex(ValueError, "winding"):
            verify(poly, size, dict(local, tiles=""))
        *_, size, poly = next(cases)
        with self.assertRaisesRegex(ValueError, "tile format"):
            verify(poly, size, dict(cut, tiles=cut["tiles"].replace("-", "-0-", 1)))
        with self.assertRaisesRegex(ValueError, "angular lift"):
            verify(poly, size, dict(cut, tiles="0 " + cut["tiles"]))
        with self.assertRaisesRegex(ValueError, "center outside"):
            verify(poly, size, dict(cut, center_x="-100"))
        with self.assertRaisesRegex(ValueError, "floor"):
            verify(poly, size, dict(cut, side2_floor="2"))

    def test_reject_unsupported_search(self):
        with self.assertRaises(ValueError):
            search([(0, 0), (1, 0), (1, 1)], 2)
        with self.assertRaises(ValueError):
            search([(0, 0), (0, 2), (3, 2), (3, 0)], 2, mesh=3)


class Rectilinear(unittest.TestCase):
    def test_circuits_and_vertex_motion(self):
        def det(a, b):
            return a[0] * b[1] - a[1] * b[0]

        normals = set(product((-1, 0, 1), repeat=2)) - {(0, 0)}
        triples, speed2 = set(), set()
        for a, b, c in combinations(normals, 3):
            weights = det(a, b), det(b, c), det(c, a)
            if min(weights) > 0 or max(weights) < 0:
                triples.add(tuple(sorted(abs(w) // gcd(*weights) for w in weights)))
        self.assertEqual(triples, {(1, 1, 1), (1, 1, 2)})
        for a, b in combinations(normals, 2):
            if det(a, b):
                dx = Q(b[1] - a[1], det(a, b))
                dy = Q(a[0] - b[0], det(a, b))
                speed2.add(dx**2 + dy**2)
        self.assertEqual(max(speed2), 5)

    def test_spacing_and_closed_endpoint(self):
        poly = [(1, 0), (3, 0), (3, 2), (0, 2), (0, 0)]
        self.assertEqual(spacing(poly), 2)
        self.assertEqual(side_squared_floor(poly, Q(1, 3)), Q(8, 9))
        self.assertIsNone(side_squared_floor(poly, Q(34, 100)))
        # Narrow notch with no short edge except the bottom of the notch.
        x = Q(13, 4)
        notch = [(0, 0), (6, 0), (6, 4), (x, 4), (x, 1), (3, 1), (3, 4), (0, 4)]
        self.assertEqual(spacing(notch[::-1]), Q(1, 4))
        with self.assertRaises(ValueError):
            spacing([(0, 0), (1, 0), (1, 1)])

    def test_lattice_spacing(self):
        for *_, poly in fixtures():
            self.assertGreaterEqual(spacing(poly), 1)
