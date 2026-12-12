"""v408. Exact lower certificates and inset/shear examples for polygonal caps."""
from fractions import Fraction as Q
import json

from polygon_orbit_census_v223 import _side_sq, pt, validate_jordan_polygon
from strip_square_v406 import certify
from terrain_component_degree_v337 import chart_cells


def reference(width, arc):
    """The cap starts at the upper right corner and ends on the exposed roof."""
    w = Q(width)
    arc = [(Q(x), Q(y)) for x, y in arc]
    if w <= 0 or len(arc) < 2 or arc[0] != (w, w):
        raise ValueError("expected positive width and an arc starting at (W,W)")
    a, height = arc[-1]
    if height != w or not w/2 <= a < w:
        raise ValueError("attachment must lie in the right half of the roof")
    breadth = w-min(x for x, y in arc)
    if 2*breadth**2 > w**2 or any(x > w or y < w for x, y in arc):
        raise ValueError("cap exceeds the allowed strip")
    polygon = [(Q(0), Q(0)), (w, Q(0)), *arc, (Q(0), w)]
    validate_jordan_polygon([pt(*p) for p in polygon])
    return polygon, breadth


def floor2(width, arc, error):
    """Independently apply v406 to the polygon at the theorem's stated error."""
    w, e = Q(width), Q(error)
    polygon, breadth = reference(w, arc)
    if not (0 < 6*e < w and 4*e <= w-breadth):
        raise ValueError("error outside the sharpness theorem")
    cut = w/2-e  # midpoint of (2e, W-4e)
    row = certify(polygon, (0, 0, w), cut, e)
    if not row or row['side_squared_floor'] != (w-2*e)**2/2:
        raise ArithmeticError("strip certificate failed")
    return row['side_squared_floor']


def redraw(width, arc, error, n):
    """One inscribed-base construction. The lifted cap has two short connectors."""
    w, e = Q(width), Q(error)
    polygon, _ = reference(w, arc)
    if not (0 < 2*e < w and isinstance(n, int) and n >= 2):
        raise ValueError("need a positive error below W/2 and an integer n >= 2")
    delta = e*(1-Q(1,n))
    lift = (e-delta)/4
    side = w-2*delta
    cap = [(x*side/w, side+y-w+lift) for x, y in polygon[2:-1]]
    height = max(y for x, y in cap)
    shear = (e-delta)/(4*height)
    points = [(0, 0), (side, 0), (side, side), *cap, (cap[-1][0], side), (0, side)]
    moved = [(delta+x+shear*y, delta+y) for x, y in points]
    # The two repeated parameters implement pauses. The strict slack permits
    # replacing them by increasing homeomorphisms, as in the proof.
    paused = [*polygon[:3], *polygon[2:-1], *polygon[-2:]]
    cost = max(abs(u-v) for p, q in zip(paused, moved, strict=True) for u, v in zip(p, q))
    if cost >= e:
        raise ArithmeticError("registration lacks strict slack")
    validate_jordan_polygon([pt(*p) for p in moved])
    return moved, cost, delta


CASES = {
    "narrow": ([(8, 8), (8, 22), (6, 22), (6, 8)], Q(5, 4)),
    "sloping": ([(8, 8), (5, 19), (4, 8)], Q(1)),
    "overhang": ([(8, 8), (7, 15), (3, 18), (6, 8)], Q(3, 4)),
}


def report():
    rows = []
    for name, (arc, error) in CASES.items():
        lower = floor2(8, arc, error)
        for n in (4, 64):
            polygon, cost, delta = redraw(8, arc, error, n)
            maximum = max(_side_sq(q) for _, cell in chart_cells(polygon) for q in cell)
            rows.append(dict(case=name, n=n, error=str(error), delta=str(delta),
                             paused_cost=str(cost), lower2=str(lower), largest2=str(maximum)))
    return rows


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
