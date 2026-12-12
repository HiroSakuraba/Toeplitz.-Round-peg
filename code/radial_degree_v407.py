"""v407. Four-ray parity for a disk on arbitrary registered redraws.

A successful certificate excludes circumcircles through the origin on the
entire tube. On the reference, count changes of sign of F where G is positive.
The proof in the note handles corner ties, collinear edges and multiple hits.
"""
import csv
from fractions import Fraction as Q
from itertools import product
from math import lcm
import sys

from convex_shell_v307 import inside, pairs
from polygon_orbit_census_v223 import pt, validate_jordan_polygon


def _rays(n, t):
    return ((n, t), (n-t, n+t), (-t, n), (-n-t, n-t))


def _rotate(p):
    return -p[1], p[0]


def _radial_ranges(boxes, start, end):
    """Enclose all nonnegative multipliers of the interpolated ray.

    Boxes have integer coordinates. Round out to integer multipliers, using
    an extra fixed scale for resolution. Merge only overlapping enclosures.
    """
    dx, dy = start
    ex, ey = end
    x0, x1 = min(dx, ex), max(dx, ex)
    y0, y1 = min(dy, ey), max(dy, ey)
    intervals = []
    for xmin, xmax, ymin, ymax in boxes:
        lo, hi = 0, None
        for a, b, u, v in ((xmin, xmax, x0, x1), (ymin, ymax, y0, y1)):
            # Require a <= lambda*v and lambda*u <= b.
            if v > 0:
                lo = max(lo, a//v)
            elif v < 0:
                cap = -((-a)//v)
                hi = cap if hi is None else min(hi, cap)
            elif a > 0:
                break
            if u < 0:
                lo = max(lo, b//u)
            elif u > 0:
                cap = -((-b)//u)
                hi = cap if hi is None else min(hi, cap)
            elif b < 0:
                break
            if hi is not None and lo > hi:
                break
        else:
            if hi is None:
                raise ArithmeticError("unbounded sector")
            intervals.append((lo, hi))
    merged = []
    for a, b in sorted(intervals):
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(b, merged[-1][1]))
        else:
            merged.append((a, b))
    return merged


def _seam_hits(loop, ray):
    """Limiting edge hits when the ray is approached from counterclockwise."""
    x, y = ray
    hits = []
    for (a, b), (c, d) in pairs(loop):
        p, q = x*b-y*a, x*d-y*c
        if (p <= 0) != (q <= 0):
            h = Q(a*d-b*c, q-p)
            if h > 0:
                hits.append(h)
    return hits


def _positive_parity(hits, cell):
    ranges = [[h for h in values if lo <= h <= hi]
              for values, (lo, hi) in zip(hits, cell)]
    return sum(b > a+d for a, b, c, d in product(*ranges)) % 2


def _count(loop, boxes, depth):
    """Integer data in a common scale. Return None on an undecided sector."""
    n = 1 << depth
    leaves = events = parity = 0
    seams = {}

    def hits(rays):
        if rays not in seams:
            seams[rays] = [_seam_hits(loop, r) for r in rays]
        return seams[rays]

    for turn in range(4):
        stack = [(-n, 0), (0, n)]
        while stack:
            l, h = stack.pop()
            start, end = _rays(n, l), _rays(n, h)
            for _ in range(turn):
                start, end = tuple(map(_rotate, start)), tuple(map(_rotate, end))
            groups = [_radial_ranges(boxes, p, q) for p, q in zip(start, end)]
            if not all(groups):
                raise ArithmeticError("an interior center must see every ray")
            active = []
            for cell in product(*groups):
                (a, A), (b, B), (c, C), (d, D) = cell
                # F = B_ray - A_ray - D_ray, G = C_ray - A_ray - 2D_ray.
                if B < a+d or b > A+D or C < a+2*d:
                    continue
                if c <= A+2*D:
                    if h-l == 1:
                        return None
                    mid = (l+h)//2
                    stack.extend(((l, mid), (mid, h)))
                    break
                active.append(cell)
            else:
                leaves += 1
                for cell in active:
                    bit = _positive_parity(hits(start), cell) ^ _positive_parity(hits(end), cell)
                    events += bit
                    parity ^= bit
    return {'leaves': leaves, 'odd_cells': events, 'degree_mod2': parity ^ 1}


def _certify(loop, center, error, depth, pieces=1):
    if not inside(center, loop):
        return None
    # Exact integer coordinates. The extra factors sharpen outward rounding
    # after division by ray coordinates of size up to 2^(depth+1).
    scale = lcm(error.denominator, center.x.denominator, center.y.denominator,
                *(v.denominator for p in loop for v in (p.x, p.y))) << (depth+12)
    points = [(int((p.x-center.x)*scale), int((p.y-center.y)*scale)) for p in loop]
    if pieces > 1:
        # Refine the axis-aligned enclosure of oblique edges only. Use the
        # same scale for all coordinates and retain the original seam hits.
        points = [(a*pieces, b*pieces) for a,b in points]
        scale *= pieces
    e = int(scale*error)
    boxes = []
    for (x,y), (z,w) in pairs(points):
        count = pieces if x != z and y != w else 1
        dx, dy = (z-x)//count, (w-y)//count
        for j in range(count):
            a, b = x+j*dx, y+j*dy
            boxes.append((min(a,a+dx)-e, max(a,a+dx)+e,
                          min(b,b+dy)-e, max(b,b+dy)+e))
    radius2 = min(max(0, a, -b)**2 + max(0, c, -d)**2 for a,b,c,d in boxes)
    if not radius2:
        return None
    result = _count(points, boxes, depth)
    if result is not None:
        result['radius2'] = Q(radius2, scale**2)
    return result


def certify(polygon, center, error=0, depth=10, pieces=16):
    """Check one rational polygon, disk center and coordinate registration error.

    Only degree_mod2 == 1 certifies a square with squared side >= 2*radius2.
    Zero is a parity computation, not a nonexistence result. None is undecided.
    """
    loop = validate_jordan_polygon([pt(x, y) for x, y in polygon])
    error = Q(error)
    if error < 0 or not isinstance(depth, int) or depth < 0:
        raise ValueError("expected nonnegative error and integer depth >= 0")
    if not isinstance(pieces, int) or pieces < 1:
        raise ValueError("expected a positive subdivision count")
    return _certify(loop, pt(*center), error, depth, pieces)


def square_core(polygon, center, radius, error=0):
    """Corollary 407.3. Test padded edge boxes, allowing closed equalities.

    A True result guarantees side >= sqrt(2)*radius on every redraw.
    Oblique edges may need subdivision before the box test succeeds.
    """
    loop = validate_jordan_polygon([pt(x, y) for x, y in polygon])
    o = pt(*center)
    r, e = Q(radius), Q(error)
    if r <= 0 or e < 0:
        raise ValueError("expected positive radius and nonnegative error")
    if not inside(o, loop):
        return False
    for p, q in pairs(loop):
        a, b = sorted((p.x-o.x, q.x-o.x))
        c, d = sorted((p.y-o.y, q.y-o.y))
        if max(a, -b, c, -d) < r+e:
            return False
        x, y = max(-a, b)+e, max(-c, d)+e
        if min(x, y) > r and max(x, y) > 2*r:
            return False
    return True


def _centers(loop, size):
    """v341 lattice inputs only. First try the v406 grid, then eighths.

    Work in sixteenths with a unit registration error. Reject only on a
    distance upper bound below the required radius. _certify rechecks each.
    """
    pts = [(int(p.x)*16, int(p.y)*16) for p in loop]
    if any((p.x*16,p.y*16) != v for p,v in zip(loop, pts)):
        raise ValueError("expected integer vertices")
    edges = [(min(x,z)-1, max(x,z)+1, min(y,w)-1, max(y,w)+1)
             for (x,y), (z,w) in pairs(pts)]
    h = size*8
    xx, yy = zip(*pts)
    for step in (16, 2):
        for x in range(min(xx)+h, max(xx)-h+1, step):
            for y in range(min(yy)+h, max(yy)-h+1, step):
                if step == 2 and (x-h)%16 == (y-h)%16 == 0:
                    continue
                if any(max(0,a-x,x-b)**2 + max(0,c-y,y-d)**2 < (h-1)**2
                       for a,b,c,d in edges):
                    continue
                yield step, pt(Q(x,16), Q(y,16))


def write_report(stream):
    from terrain_replay_v341 import fixtures

    out = csv.writer(stream, lineterminator="\n")
    out.writerow(("kind", "seed", "i", "grid_step", "center_x", "center_y", "radius2",
                  "leaves", "odd_cells", "side2_floor"))
    for kind, seed, _, _, _, size, polygon in fixtures():
        loop = validate_jordan_polygon([pt(x,y) for x,y in polygon])
        result = None
        for step, p in _centers(loop, size):
            row = _certify(loop, p, Q(1,16), 10)
            if row and row['degree_mod2'] and 4*row['radius2'] >= (size-Q(1,8))**2:
                result = (step, p, row)
                break
        if result is None:
            out.writerow((kind, seed, size) + ("",)*7)
        else:
            step, p, row = result
            out.writerow((kind, seed, size, Q(step,16), p.x, p.y, row['radius2'],
                          row['leaves'], row['odd_cells'], 2*row['radius2']))


if __name__ == "__main__":
    write_report(sys.stdout)
