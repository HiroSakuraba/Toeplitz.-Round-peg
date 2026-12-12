# v405. The upper square action on a square base with a stepped tower

12 December 2026

The L in [v403](v403-chord-convolution-bound.md) consists of a $2\times 2$ base with a $1\times 5$ tower over one half. Its area is 9. Even the finer midpoint computation there gave an upper bound of about $1.0504$ times the area. Using the two highest vertices of a rectangle together gives an upper bound below **7.666035**. The actual piecewise linear (PL) upper square value is **7**. The sliding unit squares would require $8.5$.

Here $\ell_2(t)$ is the upper spectral invariant of Greene–Lobb at diagonal angle $t$. It has units of area. At $t=\pi/2$ the rectangles are squares. A carrier is a rectangle whose action realizes the spectral value.

There are two analytic results here. The first controls arbitrary curves in a specified region. The second determines the PL spectral value for any number of nested rectangular tiers, even when the first estimate does not apply. Both use Greene–Lobb's spectral results. The [replay](../code/tower_spectrum_v405.py) checks rational inequalities and polygonal action spectra. [v406](v406-square-in-a-strip.md) gives an independent degree argument for rough perturbations.

## 1. Two high vertices constrain the whole rectangle

Suppose a curve lies in $[0,2b]\times[0,H]$, where $H\ge 3b>0$. Above $y=2b$ all its points lie in a common vertical strip of width $b$. The strip need not be centered. For a smooth generic curve, or a registered area-convergent spectral limit in [v318](v318-v322-support-free-spectral.md), we have
$$
\ell_2(\pi/2)\ \le\ U(b,H)
= bH+\frac{2b^3}{3H}+\left(\frac{\pi}{2}-1\right)b^2.
$$

**Proof.** Write $x=\tan(t/2)\in(0,1]$ for diagonal angle $t$. The rectangle sides are $a,xa$, where $a$ is the longer length. Its diameter is $D=a\sqrt{1+x^2}$. The change of variables gives $(D/2)^2\,dt=a^2\,dx/2$. We therefore need an upper envelope for $a^2$.

If $D\le 2\sqrt2 b$, use $a^2\le 8b^2/(1+x^2)$. Otherwise each diagonal has at least one endpoint strictly above $2b$, since two low endpoints fit in the base square. In particular, the two highest corners are above $2b$.

Up to reflections and translation take the two upward side vectors to be $(r,y)$ and $(-xy,xr)$, with $r,y\ge0$ and $r^2+y^2=a^2$. If $y\le xr$, the two highest vertices can be chosen to be the ends of a long side. Their horizontal separation would be $r\ge a/\sqrt2>b$, since $a>2b$. This is impossible, including the tie. The two highest vertices thus span the short side. Consequently
$$
xy\le b,\qquad r+xy\le 2b,\qquad y\le H .
$$
Put $Y=\min(H,b/x)$. Convexity in $y$ gives
$$
a^2\le (2b-xy)^2+y^2\le\max\{4b^2,(2b-xY)^2+Y^2\}.
$$
The first entry is covered by the low-diameter bound. On $x\le b/H$ the second is at least $H^2\ge 9b^2$. On the remaining interval it is $b^2(1+x^{-2})$, which crosses the low-diameter bound at $z=\sqrt2-1>b/H$. Hence the integral is at most
$$
\frac12\left[
 \int_0^{b/H} (H^2+(2b-Hx)^2)\,dx
 + b^2\int_{b/H}^{z} (1+x^{-2})\,dx
 + 8b^2\int_z^1 \frac{dx}{1+x^2}
\right].
$$
Use $z-1/z=-2$ and $\arctan z=\pi/8$ to obtain $U$. Integration bounds the spectral value by the derivative property and $\ell_2(0)=0$. For a limit, use the upper semicontinuous radius envelope of v318, Theorem 318.2. This allows smooth approximations that leave the specified region by a vanishing amount. $\square$

**A tube with an explicit gap.** Take the actual union of the base square and a width-$b$ rectangle rising from its top to $H$. The reference area is $bH+2b^2$. For registered coordinate error at most $e$ use
$$
A_{\min}=(2b-2e)^2+(b-2e)(H-2b),\qquad
U_{\rm pad}=U(b+2e,H+2e)
$$
provided $2e<b$ and $H+2e\ge3(b+2e)$. Indeed, erode each of the two overlapping rectangles (the base and the strip extended down to the baseline) by $e$ on each face. Their open cores stay inside by winding. Translating the enlarged box by $(e,e)$ puts it in the region of Section 1 with the new parameters. In particular, every point above the enlarged base lies over the widened tower.

For $b=1,H=7$ the following entries are rounded out to six places.

| $e$ | Area floor | Upper bound on $U_{\rm pad}$ | Lower bound on $A_{\min}-U_{\rm pad}$ |
|---|---:|---:|---:|
| $0$ | $9$ | 7.666035 | 1.333965 |
| $1/50$ | $5401/625$ | 8.045495 | 0.596105 |
| $1/32$ | $2161/256$ | 8.261506 | 0.179900 |
| $1/25$ | $5179/625$ | 8.430794 | $-0.144394$ |

At $1/32$ this permits $2\omega<0.1799$ under the approximation and primitive hypotheses of [v404](v404-c0-chord-noncollapse.md). The last line is inconclusive. The angle bound alone gives no guarantee on primitive oscillation.

## 2. Exact action by varying the tier heights

**Theorem.** Start with the closed square $[0,W]^2$. Stack finitely many positive-height rectangles above it, each with horizontal interval contained in the preceding interval and strictly smaller width. A side may continue vertically through several levels. Write $w_j,h_j$ for their widths and heights and $A=W^2+\sum_j w_jh_j$. For the boundary $P$,
$$
\boxed{\ell_2(P,\pi/2)=A-W^2/2.}
$$
For admissible registered roundings with uniformly bounded lengths, every limiting upper carrier at angles approaching $\pi/2$ spans the full base width and has side at least $W/\sqrt2$. This statement concerns the PL invariant and its defining roundings. It does not assume spectral continuity for arbitrary Jordan perturbations.

**Square census.** At each height below the top, the horizontal interval immediately above that level is nested in all lower sections. At positive height its relative interior lies inside the polygon. In particular a point strictly between the abscissas of two higher points cannot be a boundary point there.

For an oblique square the lowest vertex lies strictly between the abscissas of the leftmost and rightmost vertices, both higher. Hence it lies on the baseline. Its height span equals its horizontal span, which is at most $W$. Its highest vertex lies strictly between the two outer walls, forcing its height to equal $W$. Up to cyclic relabeling all such squares are
$$
 B=(W-u,0),\quad R=(W,W-u),\quad T=(u,W),\quad L=(0,u),
$$
where $0<u<W$ and $T$ is on the exposed base roof. The side squared is $u^2+(W-u)^2\ge W^2/2$.

An axis-aligned square starting on the baseline has to span $W$, since below height $W$ its upper pair could only use the two outer walls. At a positive bottom height the two lower contacts must be the endpoints of the interval immediately above them. Indeed their upper partners project into that interval, and its interior at the lower level is off the boundary. The width cannot drop before the top contacts. Thus the other squares slide vertically in one tier of width $w_j$ and occur exactly when $h_j\ge w_j$, including equality.

**Action distances.** Let $F$ integrate $(x\,dy-y\,dx)/2$ counterclockwise from $(0,0)$. By the [v323 return formula](v323-v327-cap-winding.md), the distance of the action to $A\mathbb Z$ is the distance of the alternating sum of the four primitives to $A\mathbb Z$. For the base family,
$$
F(B)=0,\quad F(R)=W(W-u)/2,\quad
F(T)=W^2-Wu/2+E,\quad F(L)=A,
$$
using the endpoint lift for $L$ when needed. The exposed roof places the entire added tower on one side of $T$, so $E$ is either $0$ or $A-W^2$. The distance is $W^2/2$ in both cases, including the axis square. For a tier square use the two vertical sides as the return paths. The opposite directions give absolute sum $w_j^2/2$ independently of height.

**Selection.** The triangle inequality at $\pi/2+\pi/2$ and the area bound give $A/2\le\ell_2\le A$. In the PL limit take equal-area admissible smoothings with bounded lengths, as in [v398](v398-strip-action.md). One may round in shrinking corner neighborhoods, then rescale by a factor tending to one to correct area. Uniform registration and the length bound give uniform convergence of the primitives by integration by parts. Spectrality and compactness leave a limiting square or collapse. Collapse has residue zero, since all four contacts converge to one boundary parameter modulo the seam. Thus
$$
A-\ell_2(P,\pi/2)\in \{0,W^2/2\}\ \cup\ \{w_j^2/2:h_j\ge w_j\}.
$$

Now multiply every tier height by $\tau>0$, keeping the base fixed. All vertices remain distinct and move affinely. By Greene–Lobb, *Square pegs between two graphs*, [Definition 3.9 and Proposition 3.14](https://arxiv.org/pdf/2407.07798v1), the PL spectral value is continuous on this isotopy. The area deficit above is therefore continuous with values in a **fixed finite set**, so is constant. For sufficiently small positive $\tau$ every tier is too short for its own square. Collapse is excluded there by the diameter bound
$$
\ell_2\le \tfrac{\pi}{8}\big[W^2+(W+\tau\textstyle\sum_j h_j)^2\big]<W^2\le A(\tau).
$$
This leaves only $W^2/2$. No isotopy through coincident vertices at $\tau=0$ is needed. The same diameter argument handles the bare square. Finally, the angular Lipschitz bounds on the roundings are uniform, so carriers at angles tending to $\pi/2$ have the same limiting action. Strict narrowing separates every tier residue from the base residue. $\square$

For the L with $(W,w_1,h_1)=(2,1,5)$ the upper action candidates are $7$ and $17/2$. The bound from Section 1 excludes the latter and collapse, independently of the isotopy argument. The theorem also applies when a tier has squares **larger** than the base family's minimum. For example $W=4,w_1=3$ gives $3>4/\sqrt2$.

## Checks and scope

The analytic inputs for the upper value are Greene–Lobb, [*Jordan curves inscribe a positive measure of rectangles*, §2 and Theorem 5.1](https://arxiv.org/pdf/2604.17116v1), and the PL extension cited above. The computation uses [v328](../code/angular_windows_v328_v330.py) for rational bounds on $\pi$ and [v337](../code/terrain_component_degree_v337.py) for full closed edge charts. It evaluates the same lift of the alternating primitive at all vertices of each chart. Equality there implies constancy throughout the affine cell. It also checks the minimum side along each segment, including interior minima.

Run from the repository root to reproduce the [data](../results/v405/tower-spectrum.json).

~~~sh
python code/tower_spectrum_v405.py | diff - results/v405/tower-spectrum.json
python tests/test_tower_spectrum_v405.py -v
~~~

These checks do not compute Floer differentials. Non-nested roofs can admit other square configurations, so the finite list used in the continuity argument would need a new justification.
