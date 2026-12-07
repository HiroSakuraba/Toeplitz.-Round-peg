"""v404: C0-stable chord-convolution non-collapse tubes.

Combines v403's outward-sound midpoint-binned chord-convolution upper bound with
v330's oscillation exclusion (Lemma 330.1) to certify explicit C0 perturbation tubes
of radius eps > 0 around arbitrary polygons P (convex or non-convex) on which:
  1. Every curve gamma in the eps-tube has U_bin(gamma) <= U_pad(P, eps),
  2. Every homotopically equivalent Jordan curve gamma in the eps-tube has enclosed
     area A(gamma) >= A_min(P, eps) = A(P) - L(P)*eps - n*pi*eps^2, and
  3. The spectral gap G(P, eps) = min(A_min/2, A_min - U_pad(P, eps)) is strictly
     positive, yielding an explicit oscillation budget omega_max = G(P, eps) / 2.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
from mpmath import iv

from chord_convolution_v403 import _segment_x_range_in_y_band, polygon_area
from global_controls_v397 import chamber

ROOT = Path(__file__).resolve().parents[1]
iv.dps = 30


def polygon_perimeter(P: np.ndarray) -> float:
    e = np.roll(P, -1, axis=0) - P
    return float(np.sum(np.sqrt(np.sum(e * e, axis=1))))


def area_lower_bound(P: np.ndarray, eps: float) -> float:
    """Elementary outward-sound lower bound on enclosed area of any homotopically
    equivalent Jordan curve inside the closed eps-neighborhood of an n-gon P:
      Area(N_eps(P) cap Omega_P) <= L(P)*eps + n*pi*eps^2.
    """
    A = polygon_area(P)
    L = polygon_perimeter(P)
    n = len(P)
    pi_up = float(iv.pi.b)
    return A - L * eps - n * pi_up * eps * eps


def padded_chord_convolution_bound(P: np.ndarray, eps: float, M: int = 120, grid_n: int = 8) -> float:
    """Outward-sound upper bound on U_bin(gamma) for any curve gamma with d_H(gamma, P) <= eps."""
    if M % 2 != 0 or M < 8:
        raise ValueError("M must be an even integer >= 8")
    if eps < 0:
        raise ValueError("eps must be nonnegative")
    n = len(P)
    diff = P[:, None, :] - P[None, :, :]
    D = float(np.sqrt(np.max(np.sum(diff * diff, axis=2)))) * (1.0 + 1e-12) + 2.0 * eps

    Delta_iv = iv.pi / M
    half_iv = Delta_iv / 2
    sin_half_up = float(iv.sin(half_iv).b)
    inv_cos_up = float((1 / iv.cos(half_iv)).b)
    Delta_up = float(Delta_iv.b)
    eps_perp = D * sin_half_up

    xmin, ymin = P.min(axis=0) - eps
    xmax, ymax = P.max(axis=0) + eps
    xs_g = np.linspace(xmin, xmax, grid_n + 1)
    ys_g = np.linspace(ymin, ymax, grid_n + 1)
    boxes = [
        (xs_g[ix], xs_g[ix + 1], ys_g[iy], ys_g[iy + 1])
        for ix in range(grid_n)
        for iy in range(grid_n)
    ]
    R = len(boxes)
    bc = np.array([[[a, c], [b, c], [b, d], [a, d]] for (a, b, c, d) in boxes], dtype=float)

    c_up = np.zeros((R, M), dtype=float)
    h_min = D

    for k in range(M):
        ang = (k + 0.5) * math.pi / M
        ca, sa = math.cos(ang), math.sin(ang)
        rx = P[:, 0] * ca + P[:, 1] * sa
        ry = -P[:, 0] * sa + P[:, 1] * ca
        w_perp = (float(ry.max() - ry.min()) + 2.0 * eps) * (1.0 + 1e-12)
        if w_perp < h_min:
            h_min = w_perp

        bx = bc[:, :, 0] * ca + bc[:, :, 1] * sa
        by = -bc[:, :, 0] * sa + bc[:, :, 1] * ca
        bx0, bx1 = bx.min(axis=1), bx.max(axis=1)
        by0, by1 = by.min(axis=1), by.max(axis=1)

        for r_idx in range(R):
            y_lo = by0[r_idx] - 0.5 * eps_perp - eps - 1e-12
            y_hi = by1[r_idx] + 0.5 * eps_perp + eps + 1e-12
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
                x_lo -= eps
                x_hi += eps
                span = min(
                    x_hi - x_lo,
                    2.0 * max(0.0, bx1[r_idx] - x_lo),
                    2.0 * max(0.0, x_hi - bx0[r_idx]),
                )
                c_up[r_idx, k] = min(D, span * inv_cos_up * (1.0 + 1e-12))

    K = M // 2
    c2 = c_up * c_up
    total = 0.0
    for j in range(K):
        c2s = np.maximum(np.roll(c2, -j, axis=1), np.roll(c2, -(j + 1), axis=1))
        m_ch = 0.25 * float(np.max(np.minimum(c2, c2s)))
        if j > 0:
            m_st = float(((iv.mpf(h_min) ** 2) / (4 * (iv.sin(j * Delta_iv / 2) ** 2))).b)
            m_j = min(m_ch, m_st)
        else:
            m_j = m_ch
        total += m_j * Delta_up
    return total


def certify_c0_tube(P: np.ndarray, eps: float, M: int = 120, grid_n: int = 8) -> dict:
    """Certify spectral gap G(P, eps) and oscillation budget omega_max = G/2 on the eps-tube."""
    A_min = area_lower_bound(P, eps)
    U_pad = padded_chord_convolution_bound(P, eps, M=M, grid_n=grid_n)
    G = min(0.5 * A_min, A_min - U_pad) if A_min > 0 else -1.0
    return {
        "eps": eps,
        "A_min": A_min,
        "U_pad": U_pad,
        "gap": G,
        "omega_max": 0.5 * G if G > 0 else 0.0,
        "certified": bool(G > 0),
    }


def max_certified_eps(P: np.ndarray, M: int = 120, grid_n: int = 8) -> dict:
    """Bisect to find the largest certified C0 tube radius eps_max > 0."""
    c0 = certify_c0_tube(P, 0.0, M=M, grid_n=grid_n)
    if not c0["certified"]:
        return {"eps_max": 0.0, "half_tube": c0}
    A = polygon_area(P)
    L = polygon_perimeter(P)
    lo, hi = 0.0, 0.2 * A / L
    while certify_c0_tube(P, hi, M=M, grid_n=grid_n)["certified"]:
        lo = hi
        hi *= 1.5
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        if certify_c0_tube(P, mid, M=M, grid_n=grid_n)["certified"]:
            lo = mid
        else:
            hi = mid
    half = certify_c0_tube(P, 0.5 * lo, M=M, grid_n=grid_n)
    return {"eps_max": lo, "half_tube": half}


def run_benchmark() -> list[dict]:
    th64 = np.linspace(0.0, 2.0 * math.pi, 64, endpoint=False)
    circle = np.column_stack([np.cos(th64), np.sin(th64)])
    ell3 = np.column_stack([3.0 * np.cos(th64), np.sin(th64)])
    tri = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, math.sqrt(3.0) / 2.0]])
    pent = np.column_stack([
        np.cos(np.linspace(0.0, 2.0 * math.pi, 5, endpoint=False)),
        np.sin(np.linspace(0.0, 2.0 * math.pi, 5, endpoint=False)),
    ])
    ch1 = np.array([[float(x), float(y)] for x, y in chamber(1)], dtype=float)

    shapes = [
        ("circle_64", circle),
        ("regular_pentagon", pent),
        ("equilateral_triangle", tri),
        ("ellipse_3x1_64", ell3),
        ("v398_chamber_1", ch1),
    ]
    f402 = ROOT / "results" / "v402" / "fifteen-gon.json"
    if f402.exists():
        d402 = json.loads(f402.read_text(encoding="utf-8"))
        D402 = d402["denom"]
        P402 = np.array([[x / D402, y / D402] for x, y in d402["vertices_num"]], dtype=float)
        shapes.append(("v402_fifteen_gon", P402))

    rows = []
    for name, P in shapes:
        res = max_certified_eps(P, M=120, grid_n=8)
        rows.append({
            "name": name,
            "vertices": len(P),
            "area": polygon_area(P),
            "perimeter": polygon_perimeter(P),
            "eps_max": res["eps_max"],
            "half_tube": res["half_tube"],
        })
    return rows


def main() -> None:
    rows = run_benchmark()
    out_dir = ROOT / "results" / "v404"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "c0-tubes.json"
    out_path.write_text(json.dumps({"rows": rows}, indent=2) + "\n", encoding="utf-8")
    print(f"{'Shape':22s} | {'Area A':>8s} | {'eps_max':>9s} | {'G(eps/2)':>9s} | {'omega_max':>10s}")
    print("-" * 70)
    for r in rows:
        ht = r["half_tube"]
        print(f"{r['name']:22s} | {r['area']:8.3f} | {r['eps_max']:9.5f} | {ht['gap']:9.4f} | {ht['omega_max']:10.4f}")


if __name__ == "__main__":
    main()
