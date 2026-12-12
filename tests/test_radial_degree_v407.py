import csv
from fractions import Fraction as Q
from io import StringIO
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

from polygon_orbit_census_v223 import census_polygon, dot, pt, sub
from radial_degree_v407 import _radial_ranges, _rays, _rotate, _seam_hits, certify, square_core, write_report


class FourRays(unittest.TestCase):
    def test_direct_orbit_census(self):
        # Small generic perturbations so every square has regular contacts.
        cases = [
            ([(-6005, -7008), (1000, -7001), (999, 996), (-6005, 994)],
             (0, 0), 1, 1, 2),
            ([(5, -7), (2992, -6), (2998, 7999), (2008, 7992), (1998, 6005),
              (999, 6006), (1000, 2992), (-3, 3005)], (1500, 4500), 3, 2, 1),
            ([(2, 0), (1996, -2), (2002, 6995), (994, 7004), (995, 2003), (3, 2000)],
             (1000, 1000), 3, 1, 0),
        ]
        for polygon, center, total, protected, odd_cells in cases:
            origin = pt(*center)
            census = census_polygon([pt(*v) for v in polygon])
            self.assertEqual(census.count, total)
            self.assertFalse(census.isolated_singular_charts)
            self.assertFalse(any(s.has_polygon_vertex for s in census.squares))
            row = certify(polygon, center, 10, pieces=1)
            self.assertEqual(row["odd_cells"], odd_cells)
            count = 0
            for square in census.squares:
                p, _, q, _ = square.vertices
                wall = dot(sub(p, origin), sub(q, origin))
                self.assertNotEqual(wall, 0)
                if wall < 0:
                    count += 1
                    self.assertGreaterEqual(square.side_squared, 2*row["radius2"])
            self.assertEqual(count, protected)
            self.assertEqual(row["degree_mod2"], protected % 2)

    def test_long_arms_and_scale(self):
        a = Q(1, 4)
        arm = [(-1, 1), (-1, a), (-100, a), (-100, -a), (-1, -a)]
        cross = []
        for _ in range(4):
            cross.extend(arm)
            arm = list(map(_rotate, arm))
        row = certify(cross, (0, 0), a)
        self.assertEqual((row["degree_mod2"], row["radius2"]), (1, Q(9, 16)))
        other = [(5*y+2, 5*x-1) for x, y in cross[::-1]]
        scaled = certify(other[3:]+other[:3], (2, -1), 5*a)
        self.assertEqual(scaled["radius2"], 25*row["radius2"])
        self.assertEqual(scaled["degree_mod2"], 1)

    def test_full_width_arms_with_diagonal_far_point(self):
        def polygon(box, width):
            arm = [(-box, box), (-box, width), (-100, width), (-100, -width), (-box, -width)]
            curve = []
            for _ in range(4):
                curve.extend(arm)
                arm = list(map(_rotate, arm))
            return curve
        self.assertTrue(square_core(polygon(2, 1), (0, 0), 1))
        self.assertFalse(square_core(polygon(2, 1), (0, 0), 1, Q(1,100)))
        self.assertTrue(square_core(polygon(Q(7,4), Q(3,4)), (0, 0), 1, Q(1,4)))
        self.assertFalse(square_core(polygon(2, 1), (0, 0), Q(5,2)))
        self.assertFalse(square_core(polygon(2, 1), (0, 200), 1))
        with self.assertRaises(ValueError):
            square_core(polygon(2, 1), (0, 0), 0)

    def test_real_wall_and_invalid_inputs(self):
        # Center (1,2) lies on a circumcircle in the sliding side-two family.
        rectangle = [(0, 0), (2, 0), (2, 7), (0, 7)]
        self.assertIsNone(certify(rectangle, (1, 2)))
        self.assertIsNone(certify(rectangle, (10, 10)))
        self.assertIsNone(certify(rectangle, (1, 1), 1))
        for args in ({"depth": -1}, {"error": -1}, {"pieces": 0}):
            with self.assertRaises(ValueError):
                certify(rectangle, (1, 1), **args)
        with self.assertRaises(ValueError):
            certify([(0, 0), (3, 3), (3, 0), (0, 3)], (1, 1))

    def test_oblique_edges_and_continuum(self):
        diamond = [(0, 2), (2, 0), (0, -2), (-2, 0)]
        self.assertIsNone(certify(diamond, (0, 0), pieces=1))
        row = certify(diamond, (0, 0))
        self.assertEqual(row["degree_mod2"], 1)
        self.assertTrue(1 < row["radius2"] <= 2)

    def test_seam_rule_and_rotated_ranges(self):
        # The positive ray coincides with a ledge. Only one end is seen
        # after an infinitesimal CCW rotation. A tangent contributes twice.
        poly = [(-2, -1), (3, -1), (3, 0), (1, 0), (1, 2), (-2, 2)]
        self.assertEqual(_seam_hits(poly, (1, 0)), [1])
        tangent = [(-1, -1), (3, -1), (3, 2), (2, 0), (1, 2), (-1, 2)]
        self.assertEqual(sorted(_seam_hits(tangent, (1, 0))), [2, 2, 3])
        for p, q in zip(_rays(8, -8), _rays(8, 0)):
            for _ in range(4):
                x, y = (2*p[0]+q[0])*5, (2*p[1]+q[1])*5
                ranges = _radial_ranges([(x, x, y, y)], p, q)
                self.assertTrue(any(a <= 15 <= b for a, b in ranges))
                p, q = _rotate(p), _rotate(q)

    def test_ledger_and_increment(self):
        stream = StringIO()
        write_report(stream)
        self.assertEqual(stream.getvalue(), (ROOT / "results/v407/radial-frames.csv").read_text())
        rows = list(csv.DictReader(StringIO(stream.getvalue())))
        with (ROOT / "results/v406/strip-frames.csv").open() as f:
            old = {(r["kind"], r["seed"]) for r in csv.DictReader(f) if r["cut"]}
        self.assertEqual(len(rows), 476)
        for kind, first, extra, added in (("terrain", 183, 13, 98), ("union", 99, 8, 92)):
            hits = [r for r in rows if r["kind"] == kind and r["grid_step"]]
            self.assertEqual(len(hits), first+extra)
            self.assertEqual(sum(r["grid_step"] == "1" for r in hits), first)
            self.assertEqual(sum((kind, r["seed"]) not in old for r in hits), added)
            for r in hits:
                self.assertEqual(int(r["odd_cells"]) % 2, 0)
                self.assertGreaterEqual(Q(r["side2_floor"]), (Q(r["i"])-Q(1, 8))**2/2)


if __name__ == "__main__":
    unittest.main()
