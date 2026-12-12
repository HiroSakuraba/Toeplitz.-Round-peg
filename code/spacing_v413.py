"""Exact spacing and squared side floor for registered rectilinear redraws."""
from fractions import Fraction
from itertools import combinations

from polygon_orbit_census_v223 import pt, validate_jordan_polygon


def spacing(polygon):
    """Minimum sup distance between nonincident edges after merging straight runs."""
    vertices = validate_jordan_polygon([pt(*point) for point in polygon])
    corners = []
    for a, b, c in zip(vertices[-1:] + vertices[:-1], vertices, vertices[1:] + vertices[:1]):
        if a.x != b.x and a.y != b.y:
            raise ValueError("expected a rectilinear polygon")
        if a.x != c.x and a.y != c.y:
            corners.append(b)

    def boxes():
        for a, b in zip(corners, corners[1:] + corners[:1]):
            yield min(a.x, b.x), max(a.x, b.x), min(a.y, b.y), max(a.y, b.y)

    def distance(first, second):
        x, X, y, Y = first
        u, U, v, V = second
        return max(x - U, u - X, y - V, v - Y)

    walls = list(boxes())
    return min(
        distance(walls[i], walls[j])
        for i, j in combinations(range(len(walls)), 2)
        if 1 < j - i < len(walls) - 1
    )


def side_squared_floor(polygon, error):
    """Return None when the gap lemma supplies no certificate."""
    e = Fraction(error)
    if e < 0:
        raise ValueError("negative registration error")
    delta = spacing(polygon)
    if 6 * e > delta:
        return None
    return (delta - 2 * e) ** 2 / 2
