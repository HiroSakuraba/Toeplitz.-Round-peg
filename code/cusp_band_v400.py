"""Exact two-arm square census on the turning points of the v400 cusp."""
from fractions import Fraction as Q
from itertools import product

K = Q(1, 1024)
A = Q(1, 16)
L = Q(1, 8)


def turn_data(b, peak):
    """Half-width and one-sided slopes of the centerline and half-width."""
    if peak:
        return Q(5, 2)*K*b*b, (A, -A), (6*K*b, -K*b)
    return 2*K*b*b, (-A, A), (-K*b, 8*K*b)


def clip(interval, intercept, slope):
    """Restrict a closed interval to intercept + slope*x >= 0."""
    left, right = interval
    if slope > 0:
        left = max(left, -intercept / slope)
    elif slope < 0:
        right = min(right, -intercept / slope)
    elif intercept < 0:
        return None
    return (left, right) if left <= right else None


def chart_at(x, lower, upper, width, pieces):
    """Three-corner solution on four specified affine extensions."""
    i, j, l, m = pieces
    v0 = (lower[j] - lower[i])*x
    u0 = 2*width + (upper[l] - lower[i])*x
    u = (u0 - upper[l]*v0) / (1 + upper[l]*lower[j])
    v = v0 + lower[j]*u
    abscissae = (x, x+u, x-v, x+u-v)
    defect = 2*width + upper[m]*abscissae[3] - lower[i]*x - u - v
    return abscissae, defect, u, v


def enumerate_turn(b, peak):
    """Return isolated roots and any intervals of roots, in local x coordinates."""
    w, center, width_slopes = turn_data(b, peak)
    lower = tuple(h-s for h, s in zip(center, width_slopes))
    upper = tuple(h+s for h, s in zip(center, width_slopes))
    roots = set()
    flat = set()
    for pieces in product((0, 1), repeat=4):
        args = (lower, upper, w, pieces)
        p, f, _, _ = chart_at(Q(0), *args)
        q, g, _, _ = chart_at(Q(1), *args)
        interval = (-b/64, b/64)
        for side, p0, p1 in zip(pieces, p, q):
            sign = 2*side-1
            interval = clip(interval, sign*p0, sign*(p1-p0))
            if interval is None:
                break
        if interval is None:
            continue
        left, right = interval
        if f == g:
            if f != 0:
                continue
            if left < right:
                flat.add((left, right))
                continue
            x = left
        else:
            x = -f / (g-f)
        if left <= x <= right:
            xs, residual, u, v = chart_at(x, *args)
            assert residual == 0 and u > 0
            roots.add((x, u, v))
    return sorted(roots), sorted(flat)


if __name__ == "__main__":
    for j in (1, 2, 4, 8, 16, 32):
        b = Q(1, 2**j)
        counts = []
        for peak in (True, False):
            roots, flat = enumerate_turn(b, peak)
            counts.append((len(roots), len(flat)))
        print(f"j={j:2}  (isolated roots, flat charts)  peak={counts[0]}  trough={counts[1]}")
