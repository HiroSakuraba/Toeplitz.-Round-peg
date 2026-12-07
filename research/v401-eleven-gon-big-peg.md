# v401. A rational eleven-gon strictly below the v247 Big Peg ratio

**Research program:** Benjamin John Schulz  
**Date:** 7 December 2026  
**Status:** Rigorous rational certificate with exhaustive maximum-square enumeration (`v243`), independent four-parameter orbit census (`v223`), strict interior disk containment (`v243`), and global quadtree inradius upper bound (`v246`). Floating-point optimization proposes coordinates only; every theorem assertion uses exact `Fraction` arithmetic.

## Main result

For a simple Jordan polygon $P$, write $J(P) = s_{\max}(P)/r_{\mathrm{in}}(P)$, where $s_{\max}$ is the largest side of any boundary-inscribed nondegenerate square and $r_{\mathrm{in}}$ is the global inradius of the bounded region.

**Theorem.** The rational eleven-gon $P_{401}$, recorded in [eleven-gon.json](../results/v401/eleven-gon.json), has strictly smaller true Big Peg ratio than the previous `v247` ten-gon:
$$
J(P_{401}) < J(P_{247}).
$$

Outward-rounded decimal displays (not inputs to any comparison):

| Polygon | Vertices | Rigorous interval for true $J(P)$ |
|---|---:|---|
| Previous `v245` | 10 | $1.408695279085 < J(P_{245}) < 1.408695282631$ |
| Previous `v247` | 10 | $1.408354586822 < J(P_{247}) < 1.408354586829$ |
| New `v401` | 11 | $1.403509734664 < J(P_{401}) < 1.403510030642$ |

The certified drop below `v247` exceeds **$0.0048445$** (more than $14\times$ larger than the `v245` to `v247` improvement). Consequently any universal Big Peg lower-bound constant $c$ must satisfy $c < 1.403510030642$.

## Exact rational coordinates

All eleven vertices share denominator **$100{,}000$** ($P_{401,i} = (X_i/100000,\, Y_i/100000)$ in cyclic order):

| Vertex | $X_i$ | $Y_i$ |
|---:|---:|---:|
| 0 | 341714 | -47257 |
| 1 | 171142 | 125535 |
| 2 | 28559 | 108373 |
| 3 | -101366 | 84316 |
| 4 | -65795 | 207001 |
| 5 | -89840 | 234921 |
| 6 | -309761 | 99144 |
| 7 | -288182 | 7983 |
| 8 | 5908 | -110021 |
| 9 | 61384 | -132397 |
| 10 | 95047 | -32636 |

$P_{401}$ was obtained by inserting a single non-collinear kink on edge 1 of `P_247` and optimizing all eleven vertices simultaneously before rationalizing to denominator $100{,}000$.

## Certificate components

1. **Maximum inscribed square (`v243` + `v223`).**
   - `v243.maximum_square` exhausts all **29,282** ordered edge-assignment/orientation charts (including all 22 singular feasible charts) and certifies $s_{\max}(P_{401}) \approx 1.412531916291$ on edge assignment `(2, 5, 6, 7)`.
   - `v223.census_polygon` independently exhausts **28,380** four-parameter charts with **0 singular charts** and confirms that $P_{401}$ carries **exactly one geometric square orbit**, with all four contacts strictly in edge interiors (`has_polygon_vertex = False`).
2. **Global inradius (`v243` + `v246`).**
   - **Lower bound:** At the exact rational center $C_{401} = (1032823/10^9,\, 7506077/10^9)$, `v243.contained_disk` verifies strict interior containment and `v246.min_boundary_distance_squared` certifies $r_{\mathrm{in}}(P_{401}) \ge r_{\mathrm{lower}} \approx 1.006428087760$.
   - **Upper bound:** `v246.certify_global_radius_upper` covers the entire bounding box in **709 visited boxes** (516 boundary-covered, 16 exterior, 177 split, maximum depth 25) to certify $r_{\mathrm{in}}(P_{401}) \le 10064283/10^7 = 1.0064283$.

## Geometric observation: phantom cliffs

During the search that produced $P_{401}$, both `P_247` and deeper refinements of $P_{401}$ sat razor-close to discontinuous cliffs where a larger dormant four-edge square pops into existence at a vertex—for example, `P_247` has a near-miss square of side $\approx 2.4943$ on `(1, 4, 6, 6)` missing vertex 7 by $t - 1 \approx 3\times 10^{-8}$. Free 10-gon moves stayed pinned near `1.40835`, whereas inserting a kink on an active edge immediately broke through to `1.40351`. Adding an explicit cliff-margin penalty on near-miss larger squares is the natural next step for probing whether 11- to 16-gons can push below `1.40`.

## Replay

Run from the repository root:

```sh
python code/big_peg_eleven_v401.py
python tests/test_big_peg_eleven_v401.py -v
```

[Code](../code/big_peg_eleven_v401.py) · [Tests](../tests/test_big_peg_eleven_v401.py) · [Data](../results/v401/eleven-gon.json)
