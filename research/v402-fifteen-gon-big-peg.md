# v402. A non-convex fifteen-gon with true Big Peg ratio below 1.30577

**Research program:** Benjamin John Schulz  
**Date:** 7 December 2026  
**Status:** Rigorous rational certificate with exhaustive maximum-square enumeration (`v243`), independent four-parameter orbit census (`v223`), strict interior disk containment (`v243`), and global quadtree inradius upper bound (`v246`). Floating-point razor-cliff optimization proposes coordinates only; every theorem assertion uses exact `Fraction` arithmetic.

## Main result

For a simple Jordan polygon $P$, write $J(P) = s_{\max}(P)/r_{\mathrm{in}}(P)$, where $s_{\max}$ is the largest side of any boundary-inscribed nondegenerate square and $r_{\mathrm{in}}$ is the global inradius of the bounded region. While convex polygons satisfy the sharp lower bound $J(P) \ge \sqrt{2}$ (`v255`), non-convex polygons can drop substantially below $\sqrt{2}$ by evicting the maximal square out of the maximal disk into an asymmetric wing.

**Theorem.** The rational fifteen-gon $P_{402}$ (with five reflex vertices), recorded in [fifteen-gon.json](../results/v402/fifteen-gon.json), satisfies
$$
J(P_{402}) < 1.305769 < J(P_{401}) < J(P_{247}) < \sqrt{2}.
$$

Outward-rounded decimal displays (not inputs to any comparison):

| Polygon | Vertices | Reflex | Rigorous interval for true $J(P)$ |
|---|---:|---:|---|
| Convex sharp floor (`v255`) | — | 0 | $J(P) \ge \sqrt{2} \approx 1.414213562373$ |
| `v247` ten-gon | 10 | 2 | $1.408354586822 < J(P_{247}) < 1.408354586829$ |
| `v401` eleven-gon | 11 | 2 | $1.403509734663 < J(P_{401}) < 1.403510030643$ |
| **New `v402` fifteen-gon** | **15** | **5** | **$1.305764769945 < J(P_{402}) < 1.305768242084$** |

This drops the certified upper bound on any universal Big Peg constant $c$ by more than **$0.10258$** below `v247` ($7.67\%$ below $\sqrt{2}$).

## Exact rational coordinates

All fifteen vertices share denominator **$1{,}000{,}000$** ($P_{402,i} = (X_i/10^6,\, Y_i/10^6)$ in cyclic order):

| Vertex | $X_i$ | $Y_i$ |
|---:|---:|---:|
| 0 | 3176165 | -570145 |
| 1 | 1765696 | 1221655 |
| 2 | 496480 | 1099785 |
| 3 | -236419 | 1029945 |
| 4 | -971321 | 828715 |
| 5 | -884123 | 1451402 |
| 6 | -673319 | 1937979 |
| 7 | -862435 | 2485441 |
| 8 | -1800503 | 1849817 |
| 9 | -2960929 | 852853 |
| 10 | -2762693 | 120904 |
| 11 | -1319743 | -458337 |
| 12 | -238864 | -1028814 |
| 13 | 602214 | -1308931 |
| 14 | 979069 | -400011 |

## Certificate components

1. **Maximum inscribed square (`v243` + `v223`).**
   - `v243.maximum_square` exhausts all **101,250** ordered edge-assignment/orientation charts and certifies $s_{\max}(P_{402}) \approx 1.358499385945$ on edge assignment `(4, 8, 9, 10)`.
   - `v223.census_polygon` independently exhausts **99,540** four-parameter charts with **0 singular charts** and confirms that $P_{402}$ carries **exactly one geometric square orbit**, with all four contacts strictly in edge interiors (`has_polygon_vertex = False`).
2. **Global inradius (`v243` + `v246`).**
   - **Lower bound:** At the exact rational center $C_{402} = (22687547/10^9,\, 9539716/10^9)$, `v243.contained_disk` verifies strict interior containment and `v246.min_boundary_distance_squared` certifies $r_{\mathrm{in}}(P_{402}) \ge r_{\mathrm{lower}} \approx 1.040383233534$.
   - **Upper bound:** `v246.certify_global_radius_upper` covers the entire bounding box in **565 visited boxes** (409 boundary-covered, 15 exterior, 141 split, maximum depth 20) to certify $r_{\mathrm{in}}(P_{402}) \le 1040386/10^6 = 1.040386$.

## Geometric mechanism

`P_402` was found by iteratively inserting kinks along the active left-wing edges of `P_401` (`11 -> 12 -> 14 -> 15` vertices) while optimizing with a razor-thin cliff barrier ($\tau = 2\times 10^{-5}$) on dormant larger four-edge squares so that rational rounding never wakes up a phantom square. The resulting polygon pins its maximal disk in a central chamber between reflex vertices while opening into two asymmetric wings, forcing its unique inscribed square into the narrower left wing where its side length is decoupled from the inradius.

## Replay

Run from the repository root:

```sh
python code/big_peg_fifteen_v402.py
python tests/test_big_peg_fifteen_v402.py -v
```

[Code](../code/big_peg_fifteen_v402.py) · [Tests](../tests/test_big_peg_fifteen_v402.py) · [Data](../results/v402/fifteen-gon.json)
