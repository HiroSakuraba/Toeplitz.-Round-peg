"""Exact signed rectangle counts on the v415 tilted notch, in twentieths."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

from convex_shell_v307 import pairs
from polygon_orbit_census_v223 import _box_vertices, _evaluate, pt, validate_jordan_polygon

# Start halfway down the right wall of the notch, in the unused region.
VERTICES = [
    (1005, 1007), (1004, 18), (998, 14), (994, 2002), (-12, 1986),
    (6, 8), (1982, -6), (2024, 2012), (1006, 1996),
]
UNITS = 20


def determinant(a, b, c, d):
    def minor(i, j, k):
        return (b[i] * (c[j]*d[k] - c[k]*d[j])
                - b[j] * (c[i]*d[k] - c[k]*d[i])
                + b[k] * (c[i]*d[j] - c[j]*d[i]))

    return (a[0] * minor(1, 2, 3) - a[1] * minor(0, 2, 3)
            + a[2] * minor(0, 1, 3) - a[3] * minor(0, 1, 2))


def roots(columns, rhs):
    """Cramer's rule for regular charts, all polytope vertices otherwise."""
    det = determinant(*columns)
    numerators = [
        determinant(*columns[:j], rhs, *columns[j+1:]) for j in range(4)
    ]
    if det == 0:
        if any(numerators):
            return
        for vertex in _box_vertices(list(zip(*columns)), rhs):
            yield vertex, 0
    elif all(min(0, det) <= x <= max(0, det) for x in numerators):
        yield tuple(Q(x, det) for x in numerators), 1 if det > 0 else -1


def census(k):
    """Yield sign and exact CCW vertices, starting with the first contact after the cut."""
    m, n = k.numerator, k.denominator

    def contributions(x, y):
        # Contributions of a contact in each of the four labels to (M, nN).
        return ((x, y, -n*x-m*y, -n*y+m*x), (-x, -y, m*y, -m*x),
                (x, y, 0, 0), (-x, -y, n*x, n*y))

    loop = validate_jordan_polygon([pt(*v) for v in VERTICES])
    edges = list(pairs(loop))
    starts = [contributions(*v) for v in VERTICES]
    directions = [contributions(c-a, d-b) for (a, b), (c, d) in pairs(VERTICES)]
    for indices in product(range(len(edges)), repeat=4):
        if indices[0] != min(indices) or len(set(indices)) == 1:
            continue
        columns = [directions[i][j] for j, i in enumerate(indices)]
        offsets = [starts[i][j] for j, i in enumerate(indices)]
        rhs = [-sum(row) for row in zip(*offsets)]
        for parameters, sign in roots(columns, rhs):
            points = _evaluate([edges[i] for i in indices], parameters)
            width = max(p.x for p in points) - min(p.x for p in points)
            height = max(p.y for p in points) - min(p.y for p in points)
            # Span is convex, so a singular chart reaching above the cutoff
            # would already have a polytope vertex above it.
            if max(width, height) <= 94 * UNITS:
                continue
            if not sign or any(t in (0, 1) for t in parameters):
                raise ValueError("large singular or endpoint contact needs local degree")
            times = [i + t for i, t in zip(indices, parameters)]
            if times[0] == min(times):
                yield sign, points


if __name__ == "__main__":
    for ratio in (Q(2, 3), Q(9, 10), Q(1), Q(10, 9), Q(3, 2)):
        counts = Counter(sign for sign, _ in census(ratio))
        print(ratio, counts[1], counts[-1], counts[1] - counts[-1])
