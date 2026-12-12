"""Rational frame and unused-point certificates for v414 and v415."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from convex_shell_v307 import inside, pairs
from deep_dents_v308 import covers_segment, segment_interval
from polygon_orbit_census_v223 import pt, validate_jordan_polygon


def cut_point(loop, left, right, lower, upper):
    """Find a point in a closed x interval and an open y interval."""
    if lower >= upper:
        return None
    for p, q in pairs(loop):
        interval = segment_interval(p, q, (left, right, lower, upper))
        if interval is None:
            continue
        t = sum(interval) / 2
        y = p.y + t * (q.y - p.y)
        if lower < y < upper:
            return p.x + t * (q.x - p.x), y
    return None


def certify(polygon, size, left, right, thickness=0, error=0, ratio=1):
    """Input box is [0,size]^2. Error bounds registered coordinate motion.

    A missing certificate or bound is inconclusive. Floor fields are squared
    lengths. Input may use rational strings and the polygon omits the closing
    duplicate vertex.
    """
    size, left, right, thickness, error, ratio = map(
        Q, (size, left, right, thickness, error, ratio)
    )
    if not (0 <= thickness < left <= right < size - thickness):
        raise ValueError("invalid frame or central strip")
    if error < 0 or ratio < 1:
        raise ValueError("expected nonnegative error and ratio at least one")

    loop = validate_jordan_polygon([pt(*p) for p in polygon])
    edge = size - thickness
    boxes = [
        (0, thickness, 0, size), (edge, size, 0, size),
        (0, size, 0, thickness), (0, size, edge, size), (left, right, 0, size),
    ]
    if not all(covers_segment(p, q, boxes) for p, q in pairs(loop)):
        return None
    cells = ((thickness, left), (right, edge))
    if not all(inside(pt((a + b) / 2, size / 2), loop) for a, b in cells):
        return None

    # Translate the enlarged box by (error,error). Both surviving open
    # cells lie inside the original cells and avoid the straight homotopy.
    outer = size + 2 * error
    frame = thickness + 2 * error
    reach = max(right, size - left) + 2 * error
    floor = outer - 2 * frame
    if reach + frame >= floor:
        return None
    result = {"square_side_squared": str(floor**2 / 2)}
    if ratio == 1 or ratio * (reach + ratio * frame) >= floor:
        return result

    # The translated image of a marked point can move from y to y+2*error.
    span = floor / ratio
    cut = cut_point(loop, left, right, outer - span, span - 2 * error)
    if cut is not None:
        result.update(
            ratio_through=str(ratio),
            reference_cut=list(map(str, cut)),
            paired_short_side_squared=str(floor**2 / (1 + ratio**2)),
        )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="JSON object with certify arguments")
    args = parser.parse_args()
    print(json.dumps(certify(**json.loads(args.input.read_text(), parse_float=Q)), indent=2))
