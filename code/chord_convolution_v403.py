"""v403: Rigorous chord-convolution and midpoint-binned upper bounds for l_2(pi/2).

Generalizes v398's single-box strip bound by bounding the maximum circumradius Q_max(t)
of inscribed rectangles of diagonal angle t using:
  1. Closed-form diameter + minimum-width bound U_{D,h}.
  2. Outward-sound midpoint-binned chord-convolution bound U_bin(P; M, grid_n):
     - Partition [0, pi) into M angular bins of width Delta = pi / M.
     - Cover the polygon's bounding box by a grid_n x grid_n grid of midpoint cells B_r.
     - For any chord with midpoint in B_r and angle within Delta/2 of alpha_k, both
       endpoints lie in the widened perpendicular slab of half-width eps_perp/2 where
       eps_perp = D * sin(Delta/2), and chord length <= x-span / cos(Delta/2).
     - Integrate outward-rounded min(m_chord, m_strip) over t in [0, pi/2].

Whenever U_bin(P) < Area(P), Greene-Lobb's upper spectral value l_2(pi/2) has a strict
interior action gap below A, excluding v327 endpoint saturation.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
from mpmath import iv

from global_controls_v397 import chamber

ROOT = Path(__file__).resolve().parents[1]
iv.dps = 30


def polygon_area(P: np.ndarray) -> float:
    x, y = P[:, 0], P[:, 1]
    return 0.5 * abs(float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)))


def v398_best_box_bound(P: np.ndarray, n_angles: int = 180) -> float:
    """Best rotated bounding-box v398 strip bound U(w, h) for comparison."""
    best = float("inf")
    for ang in np.linspace(0.0, math.pi / 2.0, n_angles, endpoint=False):
        c, s = math.cos(ang), math.sin(ang)
        rx = P[:, 0] * c + P[:, 1] * s
        ry = -P[:, 0] * s + P[:, 1] * c
        w, h = sorted((float(rx.max() - rx.min()), float(ry.max() - ry.min())), reverse=True)
        u = 0.5 * ((w * w + h * h) * math.atan(h / w) + h * (w - h))
        if u < best:
            best = u
    return best


def diameter_width_bound(P: np.ndarray, n_angles: int = 360) -> tuple[float, float, float]:
    """Closed-form upper bound U_{D,h} using true diameter D and minimum width h_min."""
    diff = P[:, None, :] - P[None, :, :]
    D = float(np.sqrt(np.max(np.sum(diff * diff, axis=2)))) * (1.0 + 1e-12)
    thetas = np.linspace(0.0, math.pi, n_angles, endpoint=False)
    dirs = np.column_stack([np.cos(thetas), np.sin(thetas)])
    proj = P @ dirs.T
    h_min = float((proj.max(axis=0) - proj.min(axis=0)).min()) * (1.0 + 1e-12)
    if h_min >= D / math.sqrt(2.0):
        u = float((iv.pi / 8 * iv.mpf(D) ** 2).b)
    else:
        D_iv, h_iv = iv.mpf(D), iv.mpf(h_min)
        rad = iv.sqrt(D_iv ** 2 - h_iv ** 2)
        u = float((0.5 * (D_iv ** 2 * iv.atan2(h_iv, rad) + h_iv * (rad - h_iv))).b)
    return u, D, h_min


def _segment_x_range_in_y_band(x1: float, y1: float, x2: float, y2: float, y_lo: float, y_hi: float):
    if max(y1, y2) < y_lo or min(y1, y2) > y_hi:
        return None
    xs = []
    if y_lo <= y1 <= y_hi:
        xs.append(x1)
    if y_lo <= y2 <= y_hi:
        xs.append(x2)
    dy = y2 - y1
    if abs(dy) > 1e-15:
        for yb in (y_lo, y_hi):
            t = (yb - y1) / dy
            if 0.0 <= t <= 1.0:
                xs.append(x1 + t * (x2 - x1))
    return (min(xs), max(xs)) if xs else None


def chord_convolution_bound(P: np.ndarray, M: int = 120, grid_n: int = 8) -> float:
    """Outward-sound upper bound on l_2(pi/2) via midpoint-binned chord convolution."""
    if M % 2 != 0 or M < 8:
        raise ValueError("M must be an even integer >= 8")
    n = len(P)
    diff = P[:, None, :] - P[None, :, :]
    D = float(np.sqrt(np.max(np.sum(diff * diff, axis=2)))) * (1.0 + 1e-12)

    Delta_iv = iv.pi / M
    half_iv = Delta_iv / 2
    sin_half_up = float(iv.sin(half_iv).b)
    inv_cos_up = float((1 / iv.cos(half_iv)).b)
    Delta_up = float(Delta_iv.b)
    eps_perp = D * sin_half_up

    xmin, ymin = P.min(axis=0)
    xmax, ymax = P.max(axis=0)
    xs_g = np.linspace(xmin, xmax, grid_n + 1)
    ys_g = np.linspace(ymin, ymax, grid_n + 1)
    boxes = [
        (xs_g[ix], xs_g[ix + 1], ys_g[iy], ys_g[iy + 1])
        for ix in range(grid_n)
        for iy in range(grid_n)
    ]
    R = len(boxes)
    box_corners = np.array(
        [[[a, c], [b, c], [b, d], [a, d]] for (a, b, c, d) in boxes],
        dtype=float,
    )

    c_up = np.zeros((R, M), dtype=float)
    h_min = D

    for k in range(M):
        ang = (k + 0.5) * math.pi / M
        ca, sa = math.cos(ang), math.sin(ang)
        rx = P[:, 0] * ca + P[:, 1] * sa
        ry = -P[:, 0] * sa + P[:, 1] * ca
        w_perp = float(ry.max() - ry.min()) * (1.0 + 1e-12)
        if w_perp < h_min:
            h_min = w_perp

        bx = box_corners[:, :, 0] * ca + box_corners[:, :, 1] * sa
        by = -box_corners[:, :, 0] * sa + box_corners[:, :, 1] * ca
        bx_min, bx_max = bx.min(axis=1), bx.max(axis=1)
        by_min, by_max = by.min(axis=1), by.max(axis=1)

        for r_idx in range(R):
            y_lo = by_min[r_idx] - 0.5 * eps_perp - 1e-12
            y_hi = by_max[r_idx] + 0.5 * eps_perp + 1e-12
            x_lo = float("inf")
            x_hi = float("-inf")
            for i in range(n):
                j = (i + 1) % n
                seg = _segment_x_range_in_y_band(rx[i], ry[i], rx[j], ry[j], y_lo, y_hi)
                if seg is not None:
                    if seg[0] < x_lo:
                        x_lo = seg[0]
                    if seg[1] > x_hi:
                        x_hi = seg[1]
            if x_lo <= x_hi:
                span = min(
                    x_hi - x_lo,
                    2.0 * max(0.0, bx_max[r_idx] - x_lo),
                    2.0 * max(0.0, x_hi - bx_min[r_idx]),
                )
                c_up[r_idx, k] = min(D, span * inv_cos_up * (1.0 + 1e-12))

    K = M // 2
    c2 = c_up * c_up
    total = 0.0
    for j in range(K):
        c2_shift = np.maximum(np.roll(c2, -j, axis=1), np.roll(c2, -(j + 1), axis=1))
        m_chord = 0.25 * float(np.max(np.minimum(c2, c2_shift)))
        if j > 0:
            t_lo_iv = j * Delta_iv
            m_strip = float(((iv.mpf(h_min) ** 2) / (4 * (iv.sin(t_lo_iv / 2) ** 2))).b)
            m_j = min(m_chord, m_strip)
        else:
            m_j = m_chord
        total += m_j * Delta_up
    return total


def ellipse_exact_chord_ratio(a: float, b: float) -> float:
    """Exact U_chord / Area = (2 / pi) * arctan(max(a, b) / min(a, b)) < 1 for any ellipse."""
    hi, lo = max(a, b), min(a, b)
    return (2.0 / math.pi) * math.atan(hi / lo)


def benchmark_shapes() -> list[dict]:
    th128 = np.linspace(0.0, 2.0 * math.pi, 128, endpoint=False)
    circle = np.column_stack([np.cos(th128), np.sin(th128)])
    ell3 = np.column_stack([3.0 * np.cos(th128), np.sin(th128)])
    tri = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, math.sqrt(3.0) / 2.0]])
    pent = np.column_stack([
        np.cos(np.linspace(0.0, 2.0 * math.pi, 5, endpoint=False)),
        np.sin(np.linspace(0.0, 2.0 * math.pi, 5, endpoint=False)),
    ])
    L_shape = np.array([[0, 0], [2, 0], [2, 2], [1, 2], [1, 7], [0, 7]], dtype=float)
    ch1 = np.array([[float(x), float(y)] for x, y in chamber(1)], dtype=float)

    shapes = [
        ("circle_128", circle),
        ("ellipse_3x1_128", ell3),
        ("equilateral_triangle", tri),
        ("regular_pentagon", pent),
        ("v398_chamber_1", ch1),
        ("L_shape_2_7", L_shape),
    ]

    f402 = ROOT / "results" / "v402" / "fifteen-gon.json"
    if f402.exists():
        d402 = json.loads(f402.read_text(encoding="utf-8"))
        D402 = d402["denom"]
        P402 = np.array([[x / D402, y / D402] for x, y in d402["vertices_num"]], dtype=float)
        shapes.append(("v402_fifteen_gon", P402))

    rows = []
    for name, P in shapes:
        A = polygon_area(P)
        u398 = v398_best_box_bound(P)
        uDh, D, h_min = diameter_width_bound(P)
        u1 = chord_convolution_bound(P, M=120, grid_n=1)
        u4 = chord_convolution_bound(P, M=120, grid_n=4)
        u8 = chord_convolution_bound(P, M=120, grid_n=8)
        rows.append({
            "name": name,
            "area": A,
            "v398_ratio": u398 / A,
            "u_Dh_ratio": uDh / A,
            "rig_1x1_ratio": u1 / A,
            "rig_4x4_ratio": u4 / A,
            "rig_8x8_ratio": u8 / A,
            "strict_gap_8x8": bool(u8 < A),
        })
    return rows


def main() -> None:
    rows = benchmark_shapes()
    out_dir = ROOT / "results" / "v403"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "chord-bounds.json"
    out_path.write_text(json.dumps({"rows": rows}, indent=2) + "\n", encoding="utf-8")
    print(f"{'Shape':22s} | {'v398/A':>7s} | {'U_Dh/A':>7s} | {'Rig 1x1':>7s} | {'Rig 4x4':>7s} | {'Rig 8x8':>7s} | Gap")
    print("-" * 76)
    for r in rows:
        print(
            f"{r['name']:22s} | {r['v398_ratio']:7.4f} | {r['u_Dh_ratio']:7.4f} | "
            f"{r['rig_1x1_ratio']:7.4f} | {r['rig_4x4_ratio']:7.4f} | {r['rig_8x8_ratio']:7.4f} | "
            f"{'YES' if r['strict_gap_8x8'] else 'no'}"
        )


if __name__ == "__main__":
    main()
