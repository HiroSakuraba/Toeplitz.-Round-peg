from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from cusp_v399 import DIAMETER, K, L, arm, centerline, margins, plateau_width


class CuspChecks(unittest.TestCase):
    def test_proof_constants(self):
        assert list(margins().values()) == [Q(15, 16), Q(97, 32), Q(163, 6144), K]
        assert K + 2*K*(1 + Q(1, 8)) < L
        assert Q(3, 16) + 2*K < L


    def test_oscillating_slopes_and_chord_ratio(self):
        for j in range(3, 51):
            b = Q(1, 2**j)
            assert centerline(b) == (0, 0)
            assert centerline(5*b/4) == (b*K/8, K)
            assert centerline(3*b/2) == (b*K/4, 0)
            assert centerline(7*b/4) == (b*K/8, -K)
            for sign in (-1, 1):
                assert arm(5*b/4, 0, sign)[1] > 0
                assert arm(7*b/4, 0, sign)[1] < 0
            gap = arm(b, 0, 1)[0] - arm(b, 0, -1)[0]
            assert b / gap == 8/b


    def test_entire_first_registered_mesh(self):
        shift = Q(1, 8)
        step = shift**2 / 64
        error = K*shift / 4
        # All quarter-period knots in [shift, 1+shift] are mesh points.
        # The derivative of each graph is affine between adjacent nodes.
        for sign in (-1, 1):
            previous, left_slope = arm(0, shift, sign)
            for i in range(1, int(1/step) + 1):
                value, right_slope = arm(i*step, shift, sign)
                secant = (value - previous) / step
                assert abs(secant) < L
                assert max(abs(secant-left_slope), abs(secant-right_slope)) <= error
                previous, left_slope = value, right_slope


    def test_explicit_cap_square_bracket(self):
        left, right = Q(8989, 10000), Q(8990, 10000)
        # At the root of 1-x = 2 k x^2 the two graph heights are exactly
        # one horizontal side length apart and both fit on the cap.
        assert 1-left > 2*K*left**2
        assert 1-right < 2*K*right**2
        for x in (left, right):
            lo = arm(x, 0, -1)[0]
            hi = arm(x, 0, 1)[0]
            assert -K < lo < hi < K
        assert 2*(1-right)**2 > DIAMETER**2

    def test_plateau_families_and_tilt(self):
        for j in range(41):
            b = Q(1, 2**j)
            side = b*b / 8
            for fraction in (Q(0), Q(1, 2), Q(1)):
                left = 3*b/4 + fraction*(b/4 - side)
                right = left + side
                assert plateau_width(left) == plateau_width(right) == side / 2
                top = plateau_width(right) + K*right**2
                bottom = plateau_width(left) + K*left**2
                assert (top-bottom) / side > 0
            assert (2*side**2 < DIAMETER**2) == (j >= 1)
            assert plateau_width(b/2) == K*b*b/4
            assert plateau_width(3*b/4) == K*b*b


if __name__ == "__main__":
    unittest.main()
