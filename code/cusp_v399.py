"""Exact rational controls for the two cusp families in v399."""
from fractions import Fraction as Q

K = Q(1, 16)
L = Q(1, 3)
DIAMETER = Q(1, 16)


def dyadic_floor(x):
    """Largest integer power of two at most a positive rational x."""
    if x <= 0:
        raise ValueError("a dyadic interval requires x > 0")
    b = Q(2) ** (x.numerator.bit_length() - x.denominator.bit_length())
    return b if b <= x else b / 2


def centerline(x):
    """Return h and h' at x > 0 by integrating its piecewise linear slope."""
    b = dyadic_floor(x)
    phase = (x - b) / b
    cell = int(4 * phase)
    offset = phase - Q(cell, 4)
    heights = (0, K, 0, -K, 0)
    integrals = (0, K / 8, K / 4, K / 8)
    slope = heights[cell] + 4 * offset * (heights[cell + 1] - heights[cell])
    value = b * (integrals[cell] + offset * (heights[cell] + slope) / 2)
    return value, slope


def arm(x, shift, sign):
    """Return the shifted graph's ordinate and derivative."""
    z = x + shift
    value, slope = centerline(z)
    origin = centerline(shift)[0] if shift else 0
    return (value - origin + sign * K * (z*z - shift*shift),
            slope + sign * 2 * K * z)


def plateau_width(x):
    if x == 0:
        return Q(0)
    low = dyadic_floor(x)
    high = 2 * low
    return min(K * high**2, K * low**2 + 3 * high * (x - low) / 16)


def margins():
    offset_factor = L * Q(5, 2) / (1 - L**2)
    return {
        "offset factor in units of k z^2": offset_factor,
        "slope difference in units of k z": 4 - offset_factor / 2 - Q(1, 2),
        "cap separation minus diameter": 2*K*(1-DIAMETER)**2 - (1+L)*DIAMETER,
        "plateau separation minus diameter": 2*K - DIAMETER,
    }


if __name__ == "__main__":
    for name, margin in margins().items():
        print(f"{name}: {margin}")
