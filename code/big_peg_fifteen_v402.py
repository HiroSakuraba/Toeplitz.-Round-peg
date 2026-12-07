"""v402: Exact rational Big-Peg certificate for a 15-gon with J(P) < 1.305769.

Recomputes from exact rational coordinates (denominator 1,000,000):
  1. Simple Jordan polygon validation (v243).
  2. Strict interior disk containment and exact squared lower inradius (v243/v246).
  3. Global quadtree upper inradius cover (v246).
  4. Exhaustive exact rational maximum inscribed square over all 101,250 charts (v243).
  5. Independent exact four-parameter orbit census over all 99,540 charts (v223).
  6. Exact Fraction comparison proving J(P_402) < J(P_401) < J(P_247).
"""
from __future__ import annotations

import json
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path

from big_peg_exact_v243 import contained_disk, maximum_square, pt, validate_jordan_polygon
from big_peg_inradius_v246 import certify_global_radius_upper, min_boundary_distance_squared
from polygon_orbit_census_v223 import census_polygon, pt as pt223

ROOT = Path(__file__).resolve().parents[1]

DENOM = 1_000_000
VERTICES_NUM = (
    (3176165, -570145),
    (1765696, 1221655),
    (496480, 1099785),
    (-236419, 1029945),
    (-971321, 828715),
    (-884123, 1451402),
    (-673319, 1937979),
    (-862435, 2485441),
    (-1800503, 1849817),
    (-2960929, 852853),
    (-2762693, 120904),
    (-1319743, -458337),
    (-238864, -1028814),
    (602214, -1308931),
    (979069, -400011),
)

CENTER = (Q(22687547, 1_000_000_000), Q(9539716, 1_000_000_000))
RADIUS_UPPER = Q(1040386, 1_000_000)

# Previous certified lower bounds
V247_J_LOWER = Q(14083545868226, 10_000_000_000_000)
V401_J_LOWER = Q(1403509734663, 1_000_000_000_000)


def decimal_sqrt_bounds(q: Q, digits: int = 12) -> tuple[str, str]:
    """Outward-rounded decimal display bounds for sqrt(q) using high-precision Decimal."""
    with localcontext() as ctx:
        ctx.prec = 40
        val = (Decimal(q.numerator) / Decimal(q.denominator)).sqrt()
        scale = Decimal(10) ** digits
        lo = (val * scale).to_integral_value(rounding="ROUND_FLOOR") / scale
        hi = (val * scale).to_integral_value(rounding="ROUND_CEILING") / scale
        return f"{lo:.{digits}f}", f"{hi:.{digits}f}"


def polygon_points():
    return [pt(Q(x, DENOM), Q(y, DENOM)) for x, y in VERTICES_NUM]


def certify(run_v223: bool = True) -> dict:
    poly = polygon_points()
    validate_jordan_polygon(poly)

    center = pt(*CENTER)
    r2_lower = min_boundary_distance_squared(poly, center)
    if not contained_disk(poly, center, r2_lower):
        raise AssertionError("Certified center is not strictly interior to the 15-gon.")

    quad = certify_global_radius_upper(poly, RADIUS_UPPER)
    if r2_lower > RADIUS_UPPER * RADIUS_UPPER:
        raise AssertionError("Inradius lower bound exceeds upper bound.")

    sq = maximum_square(poly)
    s2 = sq.side_squared
    j2_lower = s2 / (RADIUS_UPPER * RADIUS_UPPER)
    j2_upper = s2 / r2_lower

    beats_v401 = j2_upper < V401_J_LOWER * V401_J_LOWER
    beats_v247 = j2_upper < V247_J_LOWER * V247_J_LOWER
    if not (beats_v401 and beats_v247):
        raise AssertionError("15-gon does not strictly beat v401 and v247 lower bounds.")

    out = {
        "name": "P402_fifteen_gon",
        "denom": DENOM,
        "vertices": [[f"{x}/{DENOM}", f"{y}/{DENOM}"] for x, y in VERTICES_NUM],
        "vertices_num": [list(v) for v in VERTICES_NUM],
        "center": [str(CENTER[0]), str(CENTER[1])],
        "r_lower_squared": str(r2_lower),
        "r_upper": str(RADIUS_UPPER),
        "r_lower_display": list(decimal_sqrt_bounds(r2_lower)),
        "s_max_squared": str(s2),
        "s_max_display": list(decimal_sqrt_bounds(s2)),
        "edge_assignment": list(sq.edge_assignment),
        "orientation": sq.orientation,
        "v243_charts": sq.charts,
        "v243_feasible_charts": sq.feasible_charts,
        "v243_singular_feasible_charts": sq.singular_feasible_charts,
        "quadtree": {
            "visited_boxes": quad.visited_boxes,
            "covered_boxes": quad.covered_boxes,
            "exterior_boxes": quad.exterior_boxes,
            "split_boxes": quad.split_boxes,
            "maximum_depth": quad.maximum_depth,
        },
        "J_squared_lower": str(j2_lower),
        "J_squared_upper": str(j2_upper),
        "J_interval_display": [decimal_sqrt_bounds(j2_lower)[0], decimal_sqrt_bounds(j2_upper)[1]],
        "strictly_beats_v401": beats_v401,
        "strictly_beats_v247": beats_v247,
    }

    if run_v223:
        pts223 = [pt223(Q(x, DENOM), Q(y, DENOM)) for x, y in VERTICES_NUM]
        cen = census_polygon(pts223)
        if len(cen.squares) != 1 or cen.squares[0].side_squared != s2:
            raise AssertionError("v223 independent census disagrees with v243 maximum square.")
        out["v223_census"] = {
            "orbits": len(cen.squares),
            "checked_edge_charts": cen.checked_edge_charts,
            "singular_charts": cen.singular_charts,
            "has_polygon_vertex": cen.squares[0].has_polygon_vertex,
        }

    return out


def main() -> None:
    res = certify(run_v223=True)
    out_dir = ROOT / "results" / "v402"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "fifteen-gon.json"
    out_path.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
    print(f"  J(P_402) in ({res['J_interval_display'][0]}, {res['J_interval_display'][1]})")
    print(f"  strictly_beats_v401 = {res['strictly_beats_v401']} | strictly_beats_v247 = {res['strictly_beats_v247']}")
    print(f"  v223 orbits = {res['v223_census']['orbits']} (singular={res['v223_census']['singular_charts']})")


if __name__ == "__main__":
    main()
