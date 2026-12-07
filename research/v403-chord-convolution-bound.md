# v403. Chord-convolution and midpoint-binned upper bounds for the square spectral value

**Research program:** Benjamin John Schulz  
**Date:** 7 December 2026  
**Status:** Analytic upper bound with outward-rounded interval-arithmetic verification (`mpmath.iv`). Extends `v398`'s single-box strip bound to arbitrary directional chord profiles and midpoint grids.

## 1. The chord-convolution bound

Let $\gamma \subset \mathbb{R}^2$ be a Jordan curve enclosing area $A$, and let $\ell_2(t)$ ($t \in [0, \pi/2]$) be Greene–Lobb's upper spectral invariant. As in [v398](v398-strip-action.md), $\ell_2(0) = 0$, $\ell_2(\pi/2) \ge A/2$, and for almost every $t \in (0, \pi/2)$, $\ell_2'(t) = q_{\mathrm{spec}}(t)^2 \le Q_{\max}(t)^2$, where $Q_{\max}(t)$ is the largest circumradius of any inscribed rectangle with diagonal angle $t$.

For any direction $\alpha \in [0, \pi)$, define the maximum chord length
$$
c_\gamma(\alpha) := \sup\big\{|p - p'| : p, p' \in \gamma,\; p - p' \parallel e^{i\alpha}\big\}.
$$
Every inscribed rectangle of circumradius $q$ and diagonal directions $\alpha, \alpha + t$ has both diagonals of length $2q$ with endpoints on $\gamma$, so $2q \le \min(c_\gamma(\alpha), c_\gamma(\alpha + t))$. Integrating over $t \in [0, \pi/2]$ gives
$$
\frac{A}{2} \le \ell_2(\pi/2) \le U_{\mathrm{chord}}(\gamma) := \frac{1}{4}\int_0^{\pi/2} \max_{\alpha \in [0,\pi)} \min\!\big(c_\gamma(\alpha)^2,\, c_\gamma(\alpha + t)^2\big)\,dt.
$$

**Closed form on every ellipse.** For an ellipse with semiaxes $a \ge b > 0$, $c(\alpha) = 2ab/\sqrt{b^2\cos^2\alpha + a^2\sin^2\alpha}$ and the maximum over $\alpha$ is attained symmetrically at $\alpha = -t/2$, giving
$$
U_{\mathrm{chord}}(\text{ellipse}) = \int_0^{\pi/2} \frac{a^2 b^2}{b^2\cos^2(t/2) + a^2\sin^2(t/2)}\,dt = 2ab\arctan(a/b) < \pi ab = A
$$
for *every* aspect ratio $a/b > 0$ (exact $A/2$ on a circle), whereas `v398`'s single-box bound fails ($U \ge A$) on every ellipse.

**Two-number diameter/width bound ($U_{D,h}$).** Replacing $c_\gamma(\alpha)$ by the true diameter $D$ and combining with the minimum-width strip bound $h_{\min}/(2\sin(t/2))$ yields $U_{D,h} = \frac{\pi}{8}D^2$ for $h_{\min} \ge D/\sqrt{2}$ and $\frac12[D^2\arcsin(h_{\min}/D) + h_{\min}(\sqrt{D^2 - h_{\min}^2} - h_{\min})]$ otherwise.

## 2. Outward-sound midpoint-binned certification

The two diagonals of a rectangle share a common midpoint $m$. Covering the bounding box of a polygon $P$ by a $g \times g$ grid of closed cells $\{B_r\}$ and partitioning $[0, \pi)$ into $M$ angular bins of width $\Delta = \pi/M$:

- Any chord of direction $|\alpha - \alpha_k| \le \Delta/2$ and midpoint $m \in B_r$ has perpendicular spread at most $\varepsilon_\perp = D\sin(\Delta/2)$ in the frame rotated by $\alpha_k$, so both endpoints lie in the closed strip $[y_{\min}(B_r) - \varepsilon_\perp/2,\, y_{\max}(B_r) + \varepsilon_\perp/2]$.
- If $[x_{\rm lo}, x_{\rm hi}]$ is the horizontal span of $P$ inside that strip, then the chord length is at most $\min(x_{\rm hi} - x_{\rm lo},\, 2(x_{\max}(B_r) - x_{\rm lo}),\, 2(x_{\rm hi} - x_{\min}(B_r))) / \cos(\Delta/2)$.
- Over each angle-difference bin $t \in [j\Delta, (j+1)\Delta]$, $\alpha + t$ lies in bin $k+j$ or $k+j+1 \pmod M$. Taking the maximum over both adjacent bins and intersecting with `v398`'s strip bound $h_{\min}^2 / (4\sin^2(j\Delta/2))$ yields a strictly outward-sound upper bound $U_{\rm bin}(P; M, g) \ge \ell_2(\pi/2)$ using `mpmath.iv`.

## 3. Benchmark results (`M = 120`, outward-sound)

| Shape | `v398` box ($U/A$) | $U_{D,h}/A$ | Rigorous $1\times 1$ | Rigorous $4\times 4$ | **Rigorous $8\times 8$** | Strict gap ($U < A$)? |
|---|---:|---:|---:|---:|---:|---|
| Circle (128-gon) | 0.9999 | 0.5003 | 0.5003 | 0.5003 | **0.5003** | **Yes** |
| Regular pentagon | 1.1372 | 0.5976 | 0.5929 | 0.5910 | **0.5715** | **Yes** |
| Equilateral triangle | 1.5763 | 0.9069 | 0.8867 | 0.7653 | **0.6912** | **Yes** |
| `v398 chamber(1)` | 0.9371 | 0.9076 | 0.9420 | 0.9230 | **0.9124** | **Yes** |
| Ellipse ($3\times 1$, 128-gon) | 1.1077 | 1.0375 | 1.0225 | 0.9753 | **0.9353** | **Yes** |
| **`v402` 15-gon** | 1.4727 | 1.3135 | 1.2280 | 1.1319 | **0.9901** | **Yes** |
| L-shape `(2, 7)` | 1.3750 | 1.3750 | 1.3836 | 1.3789 | 1.3144 | No *(1.0504 at $16\times 16$)* |

Whenever $U_{\rm bin} < A$, endpoint saturation in `v327` is excluded on the curve and on sufficiently close registered area-convergent approximations. The `(2, 7)` L-shape drops from `1.3750` (`v398`) to `1.0504` at $16\times 16$ ($M = 240$), remaining a clean non-convex test fixture for tighter midpoint/chord constraints.

## Replay

Run from the repository root:

```sh
python code/chord_convolution_v403.py
python tests/test_chord_convolution_v403.py -v
```

[Code](../code/chord_convolution_v403.py) · [Tests](../tests/test_chord_convolution_v403.py) · [Data](../results/v403/chord-bounds.json)
