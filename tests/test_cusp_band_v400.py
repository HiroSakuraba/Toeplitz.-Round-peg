from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from cusp_band_v400 import A, K, L, clip, enumerate_turn


def graph(x, upper):
    """Evaluate the global fixture directly from the interpolation table."""
    if x == 0:
        return Q(0)
    if not 0 < x <= 1:
        raise ValueError("outside the graph patch")
    b = Q(1, 2)
    while x < b:
        b /= 2
    position = 4*(x/b-1)
    cell = min(int(position), 3)
    fraction = position-cell
    center = (0, Q(1, 4), 0, Q(-1, 4), 0)
    width = (1, Q(5, 2), Q(9, 4), 2, 4)
    h = A*b*((1-fraction)*center[cell] + fraction*center[cell+1])
    w = K*b*b*((1-fraction)*width[cell] + fraction*width[cell+1])
    return h+w if upper else h-w


class SquareBandTests(unittest.TestCase):
    def test_exact_roots_and_physical_sizes(self):
        for j in range(1, 33):
            b = Q(1, 2**j)
            base = K*b*b
            for peak in (True, False):
                with self.subTest(j=j, peak=peak):
                    roots, flat = enumerate_turn(b, peak)
                    self.assertFalse(flat)
                    self.assertEqual(len(roots), 1 if peak or j == 1 else 3)
                    corner = (Q(5, 4) if peak else Q(7, 4))*b
                    low, high = (Q(9, 2), 6) if peak else (3, Q(9, 2))
                    for dx, u, v in roots:
                        x = corner+dx
                        y = graph(x, False)
                        self.assertEqual(graph(x+u, False), y+v)
                        self.assertEqual(graph(x-v, True), y+u)
                        self.assertEqual(graph(x+u-v, True), y+u+v)
                        self.assertTrue((low*base)**2 < u*u+v*v < (high*base)**2)
                        self.assertTrue(all(t != corner for t in (x, x+u, x-v, x+u-v)))

    def test_monotonicity_and_event_margins(self):
        self.assertLess(4*L/(1-L), 1)
        self.assertLess(8*K/(1-L), Q(1, 100))
        self.assertGreater((A-Q(1, 2048))*2*A, Q(2, 2048))
        self.assertGreater((A-Q(8, 4096))*2*A, Q(16, 4096))
        z = Q(1, 2048)
        self.assertGreater(16*z - (A-8*z)*(2*A+9*z), 0)

    def test_cap_square_and_cutoff(self):
        f = A+4*K
        u = 2*K/(1+8*K+f*f)
        v = f*u
        left = 1-u-v
        y = graph(left, True)
        self.assertEqual(graph(left+u, True), y+v)
        self.assertEqual(graph(left+v, False), y-u)
        self.assertEqual(left+u+v, 1)
        self.assertTrue(-K < y+v-u < K)
        self.assertGreater(u*u+v*v, (3*K/2)**2)
        self.assertLess(6*K/16, K/2)
        self.assertGreater(3*K/4, K/2)
        self.assertLess(9*K/64, K/2)

    def test_parity_at_two_sequences_of_cutoffs(self):
        # All as-yet smaller shells are below the smallest wall by the size bound.
        outer_count = 1  # cap square
        for j in range(1, 17):
            b = Q(1, 2**j)
            sides2 = [u*u+v*v for peak in (False, True)
                      for _, u, v in enumerate_turn(b, peak)[0]]
            if j >= 2:
                low = (3*K*b*b)**2
                mid = (Q(9, 2)*K*b*b)**2
                self.assertEqual((outer_count + sum(s > low for s in sides2)) % 2, 1)
                self.assertEqual((outer_count + sum(s > mid for s in sides2)) % 2, 0)
            outer_count += len(sides2)

    def test_clipping_at_closed_chart_boundaries(self):
        self.assertEqual(clip((Q(-1), Q(1)), Q(-1), Q(1)), (1, 1))
        self.assertIsNone(clip((Q(-1), Q(1)), Q(-2), Q(1)))
        self.assertEqual(clip((Q(-1), Q(1)), Q(0), Q(0)), (-1, 1))


if __name__ == "__main__":
    unittest.main()
