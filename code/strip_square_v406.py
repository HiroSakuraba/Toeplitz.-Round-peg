"""v406. Exact sufficient conditions for a large square on registered redraws.

Use an open square inside the reference polygon and a narrow horizontal band
above it. All quantities are rational, including clipping on oblique edges.
"""
import csv
from fractions import Fraction as Q
from math import ceil, floor
import sys

from convex_shell_v307 import inside, pairs
from polygon_orbit_census_v223 import pt, validate_jordan_polygon


def _clip(a, b, lo, hi):
    """Parameters in [0,1] mapping into the closed interval [lo, hi]."""
    if a == b:
        return (Q(0), Q(1)) if lo <= a <= hi else None
    x, y = sorted(((lo-a)/(b-a), (hi-a)/(b-a)))
    if x > 1 or y < 0:
        return None
    return max(Q(0), x), min(Q(1), y)


def _contains_core(loop, x, y, size):
    if not inside(pt(x+size/2, y+size/2), loop):
        return False
    for a, b in pairs(loop):
        if (max(a.x, b.x) <= x or min(a.x, b.x) >= x+size or
                max(a.y, b.y) <= y or min(a.y, b.y) >= y+size):
            continue
        horizontal = _clip(a.x, b.x, x, x+size)
        vertical = _clip(a.y, b.y, y, y+size)
        # Collinear boundary edges were removed above. A lone touch is allowed.
        if horizontal and vertical and max(horizontal[0], vertical[0]) < min(horizontal[1], vertical[1]):
            return False
    return True


def band_span(loop, low, high):
    """Full horizontal span in a closed y-band. None denotes an empty band."""
    xs = []
    for a, b in pairs(loop):
        interval = _clip(a.y, b.y, low, high)
        if interval:
            xs.extend(a.x+t*(b.x-a.x) for t in interval)
    return max(xs)-min(xs) if xs else None


def _check(loop, x, y, size, cuts, error):
    w = size-2*error
    left = x-min(p.x for p in loop)+2*error
    right = max(p.x for p in loop)-x-size+2*error
    below = y-min(p.y for p in loop)+2*error
    margin = max(left, right)
    if margin+below >= w or not _contains_core(loop, x, y, size):
        return None
    for cut in cuts:
        if not 0 < cut < w-margin:
            continue
        # The shrunken core starts at y+error. Enlarge the required band
        # by error in both directions before clipping the reference edges.
        low = y+size+cut-2*error
        high = y+size+cut+left+right
        span = band_span(loop, low, high)
        if span is None or span+2*error <= w:
            return {"cut": cut, "band": (low, high), "span": span,
                    "side_squared_floor": w*w/2}
    return None


def certify(polygon, core, cut, error=0):
    """Check one (x, y, size) open core and one relative cut. None is inconclusive."""
    loop = validate_jordan_polygon([pt(x, y) for x, y in polygon])
    x, y, size = map(Q, core)
    error = Q(error)
    if size <= 0 or error < 0:
        raise ValueError("expected positive size and nonnegative error")
    return _check(loop, x, y, size, [Q(cut)], error)


def grid_witness(polygon, size, error=Q(1, 16)):
    """Try integer core origins and positive half-integer cuts in four orientations."""
    loop = validate_jordan_polygon([pt(x, y) for x, y in polygon])
    error = Q(error)
    if not isinstance(size, int) or size <= 0 or error < 0:
        raise ValueError("expected positive integer size and nonnegative error")
    cuts = [Q(k, 2) for k in range(1, 2*size)]
    for turn in range(4):
        x0, x1 = min(p.x for p in loop), max(p.x for p in loop)
        y0, y1 = min(p.y for p in loop), max(p.y for p in loop)
        if x1-x0 < 3*size:
            # A bottom margin of size or more cannot satisfy the test.
            for y in range(ceil(y0), min(floor(y1)-size+1, ceil(y0)+size)):
                for x in range(ceil(x0), floor(x1)-size+1):
                    data = _check(loop, Q(x), Q(y), Q(size), cuts, error)
                    if data:
                        return turn, x, y, data
        loop = tuple(pt(-p.y, p.x) for p in loop)
    return None


def write_report(stream):
    from terrain_replay_v341 import fixtures

    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(("kind", "seed", "i", "quarter_turns", "x", "y", "cut",
                     "band_low", "band_high", "reference_span", "floor2_at_error_1_16"))
    for kind, seed, _, _, _, size, polygon in fixtures():
        result = grid_witness(polygon, size)
        if result is None:
            writer.writerow((kind, seed, size) + ("",)*8)
            continue
        turn, x, y, data = result
        span = data["span"]
        writer.writerow((kind, seed, size, turn, x, y, data["cut"], *data["band"],
                         "empty" if span is None else span, data["side_squared_floor"]))


if __name__ == "__main__":
    write_report(sys.stdout)
