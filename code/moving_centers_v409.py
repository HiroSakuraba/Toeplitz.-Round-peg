"""Rational outer bounds for the moving-angle obstruction in v409."""
from fractions import Fraction as Q
from math import lcm
from itertools import product

from convex_shell_v307 import inside, pairs
from polygon_orbit_census_v223 import pt, validate_jordan_polygon

ANGLES = (90, 135, 180, 225)


def bounds(loop, center, r, e, pieces):
    """Integer edge boxes, inflated by the registration allowance."""
    if r <= 0 or e < 0 or not isinstance(pieces, int) or pieces < 1:
        raise ValueError("need positive radius, nonnegative error and positive pieces")
    if not inside(center, loop):
        return None
    scale = pieces*lcm(r.denominator, e.denominator, center.x.denominator,
                       center.y.denominator, *(u.denominator for p in loop for u in (p.x, p.y)))
    radius, pad = int(r*scale), int(e*scale)
    vertices = [(int((p.x-center.x)*scale), int((p.y-center.y)*scale)) for p in loop]
    boxes = []
    for (x,y), (z,w) in pairs(vertices):
        dx, dy = (z-x)//pieces, (w-y)//pieces
        for j in range(pieces):
            a, b = x+j*dx, y+j*dy
            box = (min(a,a+dx)-pad, max(a,a+dx)+pad, min(b,b+dy)-pad, max(b,b+dy)+pad)
            if nearest2(box) < radius**2:
                return None
            boxes.append(box)
    return boxes, radius


def nearest2(box):
    a,b,c,d = box
    return max(0,a,-b)**2+max(0,c,-d)**2


def corners(box):
    a,b,c,d = box
    return tuple(product((a,b), (c,d)))


def farthest2(box):
    a,b,c,d = box
    return max(-a,b)**2+max(-c,d)**2


def high(norm2, r2, angle):
    if angle == 135:
        return norm2 > 3*r2 and (norm2-3*r2)**2 > 8*r2**2
    return norm2 > (3 if angle == 225 else 5)*r2


def possible(b, c, r2, angle):
    """True is inconclusive. Check each bilinear inequality independently."""
    if max(nearest2(b)-2*farthest2(c), nearest2(c)-2*farthest2(b)) >= 0:
        return False
    # u = det(B,C)-dot(B,C), v = det(B,C)+dot(B,C).
    vals = [((x-y)*w-(x+y)*z, (x-y)*z+(x+y)*w)
            for x,y in corners(b) for z,w in corners(c)]
    if max(v for u,v in vals) <= 0:
        return False
    if angle == 135:
        return min(u for u,v in vals) <= 0 <= max(u for u,v in vals)
    if angle == 225:
        m = max(u for u,v in vals)
        return m > 0 and m*m > 2*r2*r2 and any(
            (u <= 0 and (v >= 0 or v*v <= 8*u*u)) or (v >= 0 and v*v >= 8*u*u) for u,v in vals)
    sign = 1 if angle == 180 else -1
    return (any(sign*u > r2 for u,v in vals) and
            any(7*sign*u <= v for u,v in vals))


def labels(boxes, r2, angle):
    far = [i for i, box in enumerate(boxes) if high(farthest2(box), r2, angle)]
    for i, j in product(far, repeat=2):
        if possible(boxes[i], boxes[j], r2, angle):
            yield i,j


def exclude(data):
    if data is None:
        return None
    boxes,r = data
    for angle in ANGLES:
        if next(labels(boxes,r*r,angle), None) is None:
            return angle
    return None


def certify(polygon, center, radius, error=0, pieces=4):
    """Return an excluded angle, or None if the test is inconclusive."""
    loop = validate_jordan_polygon([pt(*p) for p in polygon])
    return exclude(bounds(loop, pt(*center), Q(radius), Q(error), pieces))


def runs(mask):
    """Label consecutive True entries on a circle, including across the seam."""
    if all(mask):
        return [0]*len(mask)
    cut = mask.index(False)
    out = [None]*len(mask)
    group = -1
    for j in range(len(mask)):
        i = (cut+j) % len(mask)
        if mask[i]:
            group += int(not mask[i-1])
            out[i] = group
    return out


def center_segment(polygon, start, end, radius, error=0, pieces=8):
    """Test the 135 degree fiber over a segment of centers. None is inconclusive."""
    loop = validate_jordan_polygon([pt(*p) for p in polygon])
    p, q = pt(*start), pt(*end)
    r, e = Q(radius), Q(error)
    if e < 0:
        raise ValueError("need nonnegative error")
    mid = pt((p.x+q.x)/2, (p.y+q.y)/2)
    margin = max(abs(p.x-q.x), abs(p.y-q.y))/2
    if bounds(loop, mid, r, e+margin, pieces) is None:
        return None
    ends = [bounds(loop, c, r, e, pieces) for c in (p,q)]
    flags = [[high(farthest2(b), rad*rad, 135) for b in boxes] for boxes,rad in ends]
    # Distances to a moving center are convex. Any low box at both ends
    # separates far components throughout the segment.
    groups = runs([a or b for a,b in zip(*flags)])
    pairs_at = [sorted({(groups[i],groups[j]) for i,j in labels(boxes,rad*rad,135)})
                for boxes,rad in ends]
    if set(pairs_at[0]).isdisjoint(pairs_at[1]):
        return pairs_at
    return None


def switching_arms():
    """Attach a horizontal finger and a diagonal one at each end of the square."""
    def half(length):
        return [(1,-1), (1,-Q(1,20)), (length,-Q(1,20)), (length,0), (1,0),
                (1,1), (4,4), (Q(15,4),4), (Q(3,4),1)]
    return half(7) + [(-x,-y) for x,y in half(8)]


def nested_trace(polygon, center, radius, error=0, pieces=8):
    """Outer sets of possible ordered labels on two nested excursion levels.

    Empty survivors certify the disk bound. None means no disk clearance.
    """
    loop = validate_jordan_polygon([pt(*p) for p in polygon])
    data = bounds(loop, pt(*center), Q(radius), Q(error), pieces)
    if not data:
        return None
    boxes, r = data
    fine, coarse = (runs([farthest2(b) > k*r*r for b in boxes]) for k in (5,3))
    parent = {i:j for i,j in zip(fine,coarse) if i is not None}
    sets = {}
    for angle in ANGLES:
        level = coarse if angle == 225 else fine
        sets[angle] = {(level[i],level[j]) for i,j in labels(boxes,r*r,angle)}
    common = sets[90] & sets[135] & sets[180]
    survivors = {(i,j) for i,j in common if (parent[i],parent[j]) in sets[225]}
    return {**{str(a):sorted(s) for a,s in sets.items()}, "survivors":sorted(survivors)}


def split_arms():
    return [(1,-1),(1,0),(6,0),(6,Q(1,20)),(1,Q(1,20)),
            (1,Q(4,5)),(Q(7,2),Q(14,5)),(Q(7,2),Q(7,2)),(1,1),(-1,1),(-1,Q(1,20)),(-6,Q(1,20)),
            (-6,0),(-1,0),(-1,-1),(-Q(4,5),-1),(-4,-5),(-Q(7,2),-5),(-Q(7,10),-1)]
