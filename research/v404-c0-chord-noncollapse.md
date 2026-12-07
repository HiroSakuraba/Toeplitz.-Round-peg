# v404. C⁰-stable spectral non-collapse tubes via chord convolution

**Research program:** Benjamin John Schulz  
**Date:** 7 December 2026  
**Status:** Conditional spectral non-collapse theorem (dependent on Greene–Lobb's Theorem 5.1 and `v323–v330`'s cap/oscillation machinery) paired with outward-sound `mpmath.iv` tube certificates across six convex and non-convex base polygons.

## 1. The C⁰-stable theorem

In [v330](v328-v330-windows-ellipses-spirals.md), Lemma 330.1 ruled out small spectral carriers whenever the small-scale primitive oscillation $\omega$ obeyed $2\omega < G_{\mathrm{v330}} = \min(A/2,\, A - \pi R^2/2)$. That diameter gap is negative for every ellipse of aspect ratio $\ge 2$, for `v398 chamber(1)`, and for non-convex polygons like `v402`. Replacing $\pi R^2/2$ by the padded midpoint-binned chord-convolution bound $\overline{U}_{\mathrm{bin}}(P, \varepsilon)$ from [v403](v403-chord-convolution-bound.md) makes the spectral gap both strictly positive on those shapes and explicitly stable under $C^0$ perturbations.

For a simple $n$-gon $P$ of enclosed area $A$ and perimeter $L$, any homotopically equivalent Jordan curve $\tilde\gamma$ inside the closed $\varepsilon$-tube $N_\varepsilon(P)$ satisfies:

1. **Area lower bound:** $A(\tilde\gamma) \ge A_{\min}(P, \varepsilon) := A - L\varepsilon - n\pi\varepsilon^2$, because every point of $\Omega_P \setminus N_\varepsilon(P)$ remains inside $\tilde\gamma$ by winding-number invariance, and $\operatorname{Area}(N_\varepsilon(P) \cap \Omega_P) \le L\varepsilon + n\pi\varepsilon^2$.
2. **Padded spectral upper bound:** Every point of $\tilde\gamma$ lies within $\varepsilon$ of $P$, so widening each rotated midpoint strip in `v403` by $\varepsilon$ on both vertical sides, padding horizontal spans and $h_{\min}$ by $2\varepsilon$, and replacing $D$ by $D + 2\varepsilon$ gives an outward-sound bound $\overline{U}_{\mathrm{bin}}(P, \varepsilon) \ge \sup_{d_H(\tilde\gamma, P)\le\varepsilon} U_{\mathrm{bin}}(\tilde\gamma) \ge \ell_{\tilde\gamma}(\pi/2)$.

Set $G(P, \varepsilon) := \min\!\big(\tfrac12 A_{\min}(P, \varepsilon),\; A_{\min}(P, \varepsilon) - \overline{U}_{\mathrm{bin}}(P, \varepsilon)\big)$.

**Theorem 404.1 ($C^0$-stable chord-convolution non-collapse).** *Suppose $G(P, \varepsilon) > 0$. Let $\gamma$ be any Jordan curve in the $\varepsilon$-tube of $P$ (homotopically equivalent to $P$ in the tube) approximated by registered, area-convergent generic smooth curves $\gamma_n \to \gamma$ inside the tube. If there exist $s > 0$ and $\omega \ge 0$ such that on every sufficiently late $\gamma_n$, every inscribed rectangle with half-diagonal $\le s$ has all four contacts in an arc whose local area primitive oscillates by at most $\omega$, with*
$$
2\omega < G(P, \varepsilon),
$$
*then $\gamma$ inscribes a nondegenerate square of half-diagonal at least $s$ (side length at least $\sqrt{2}\,s$).*

*Proof.* Every late $\gamma_n$ satisfies $\ell_{\gamma_n}(\pi/2) \le \overline{U}_{\mathrm{bin}}(P, \varepsilon)$ and $A(\gamma_n) \ge A_{\min}(P, \varepsilon)$. Fix $h > 0$ with $R_{\max}^2 h < G(P, \varepsilon) - 2\omega$, where $R_{\max} = (D(P) + 2\varepsilon)/2$. By Lemma 330.1 (with $\pi R^2/2$ replaced by $\overline{U}_{\mathrm{bin}}(P, \varepsilon)$), $\ell_{\gamma_n}'(\theta) > s^2$ for almost every $\theta \in [\pi/2 - h,\, \pi/2 + h]$. Picking a regular angle $\theta_n \in [\pi/2 - 1/n,\, \pi/2 + 1/n]$ gives an inscribed $\theta_n$-rectangle on $\gamma_n$ of half-diagonal $\ge s$. Compactness of the $\varepsilon$-tube extracts a limiting inscribed square on $\gamma$ of half-diagonal $\ge s$. $\square$

## 2. Certified C⁰ tube radii (`M = 120`, `8×8` midpoint grid)

Every row below is verified outward-sound in `mpmath.iv` using the conservative $n\pi\varepsilon^2$ area penalty:

| Base polygon $P$ | Vertices | Area $A$ | Certified $\varepsilon_{\max}$ | Gap $G(\varepsilon_{\max}/2)$ | Oscillation budget $\omega_{\max}(\varepsilon_{\max}/2)$ |
|---|---:|---:|---:|---:|---:|
| `circle_64` | 64 | 3.137 | 0.06767 | 1.0149 | 0.5074 |
| `regular_pentagon` | 5 | 2.378 | 0.09447 | 0.5492 | 0.2746 |
| `equilateral_triangle` | 3 | 0.433 | 0.02552 | 0.0684 | 0.0342 |
| `ellipse_3x1_64` | 64 | 9.410 | 0.02018 | 0.3246 | 0.1623 |
| `v398_chamber_1` | 12 | 2753.852 | 0.50089 | 124.6965 | 62.3482 |
| `v402_fifteen_gon` | 15 | 10.281 | 0.00343 | 0.0512 | 0.0256 |

*(Exact computed values are written to [c0-tubes.json](../results/v404/c0-tubes.json) on replay.)*

Notably, the $3\times 1$ ellipse, `v398 chamber(1)`, and the five-reflex-vertex `v402` 15-gon all receive positive $C^0$ stability tubes and positive oscillation budgets despite having negative diameter gaps in `v330` (and failing `v398`'s single-box bound in the ellipse and `v402` cases).

## Replay

Run from the repository root:

```sh
python code/c0_chord_noncollapse_v404.py
python tests/test_c0_chord_noncollapse_v404.py -v
```

[Code](../code/c0_chord_noncollapse_v404.py) · [Tests](../tests/test_c0_chord_noncollapse_v404.py) · [Data](../results/v404/c0-tubes.json)
