"""Exact checks for the rectangle envelope and PL square actions in v405.

A tower is a square base with narrower, nested rectangular tiers above it.
The spectral selection uses the continuity argument in the note. This replay
checks the geometric candidates and the numerical inequalities over Q.
"""
from fractions import Fraction as Q
import json
from math import ceil, floor

from angular_windows_v328_v330 import area, pi_enclosure, primitive
from polygon_component_v341 import segment_floor
from polygon_orbit_census_v223 import _side_sq
from terrain_component_degree_v337 import chart_cells


def envelope(b, height, terms=16):
    """Integral bound for total width 2b, upper width b and height H >= 3b."""
    b, height = Q(b), Q(height)
    if b <= 0 or height < 3*b:
        raise ValueError("require b > 0 and H >= 3b")
    return tuple(b*height + 2*b**3/(3*height) + b*b*(pi/2-1)
                 for pi in pi_enclosure(terms))


def tube(b, height, error):
    """Area and spectral bounds for registered perturbations of a half-width tower."""
    b, height, e = Q(b), Q(height), Q(error)
    if not 0 <= 2*e < b:
        raise ValueError("require 0 <= 2e < b")
    lo, hi = envelope(b+2*e, height+2*e)
    minimum = (2*b-2*e)**2 + (b-2*e)*(height-2*b)
    gap = min(minimum/2, minimum-hi)
    return {
        "error": str(e),
        "area_lower": str(minimum),
        "upper_bound_millionths": [floor(lo*10**6), ceil(hi*10**6)],
        "ratio_upper_millionths": ceil(hi/minimum*10**6),
        "gap_lower_millionths": floor(gap*10**6),
        "strict_gap": gap > 0,
    }


def tower(width, tiers):
    """CCW vertices. Tiers are (left, right, thickness) in ascending order."""
    w = Q(width)
    if w <= 0:
        raise ValueError("base width must be positive")
    left, right = [(Q(0), Q(0))], [(w, Q(0))]
    a, b, y = Q(0), w, w
    for tier in tiers:
        x, z, h = map(Q, tier)
        if not (a <= x < z <= b and z-x < b-a and h > 0):
            raise ValueError("each tier must be narrower, nested and positive")
        if x != a:
            left.extend([(a, y), (x, y)])
        if z != b:
            right.extend([(b, y), (z, y)])
        a, b, y = x, z, y+h
    return [left[0]] + right + [(b, y), (a, y)] + left[:0:-1]


def action_census(polygon):
    """Group positive closed edge charts by exact distance to A Z.

    Use the primitive on the specified edge even at the registration seam.
    Constancy of the *lift* on the vertices then gives constancy on each
    affine cell, including the interior of every sliding family.
    """
    points = [(Q(x), Q(y)) for x, y in polygon]
    total = area(points)
    F = primitive(points + points[:1])

    def at(i, p):
        x, y = points[i]
        return F[i] + (x*p.y-y*p.x)/2

    groups = {}
    for ids, corners in chart_cells(points):
        lifts = {sum((-1)**j * at(i, square[j]) for j, i in enumerate(ids))
                 for square in corners}
        if len(lifts) != 1:
            raise ArithmeticError("nonconstant action lift")
        residue = lifts.pop() % total
        distance = min(residue, total-residue)
        low, high = segment_floor(corners), max(map(_side_sq, corners))
        if low <= 0:
            raise ArithmeticError("chart meets collapse")
        data = groups.setdefault(distance, {"charts": 0, "segments": 0,
                                            "min_side2": low, "max_side2": high})
        data["charts"] += 1
        data["segments"] += int(len(corners) == 2)
        data["min_side2"] = min(low, data["min_side2"])
        data["max_side2"] = max(high, data["max_side2"])
    return groups


def analyze(width, tiers):
    tiers = [tuple(map(Q, row)) for row in tiers]
    polygon = tower(width, tiers)
    total = area(polygon)
    selected = Q(width)**2/2
    expected = {selected} | {(b-a)**2/2 for a, b, h in tiers if h >= b-a}
    groups = action_census(polygon)
    if groups.keys() != expected:
        raise ArithmeticError("unexpected square action spectrum")
    return {
        "vertices": [[str(x), str(y)] for x, y in polygon],
        "area": str(total),
        "upper_spectral_value_by_v405": str(total-selected),
        "residue_classes": [
            {"distance": str(d), "upper_action": str(total-d),
             "charts": row["charts"], "segments": row["segments"],
             "side_squared_range": [str(row["min_side2"]), str(row["max_side2"])]}
            for d, row in sorted(groups.items(), reverse=True)
        ],
    }


def report():
    return {
        "L_2_7_tubes": [tube(1, 7, e) for e in (0, Q(1, 50), Q(1, 32), Q(1, 25))],
        "towers": {
            "L_2_7": analyze(2, [(0, 1, 5)]),
            "offset": analyze(4, [(1, 3, 2)]),
            "two_tiers": analyze(4, [(0, 3, 5), (1, 3, 3)]),
            "short_first_tier": analyze(3, [(1, 3, 1), (1, Q(3, 2), 2)]),
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
