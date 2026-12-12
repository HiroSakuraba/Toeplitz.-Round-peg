# v406. Inscribed squares from a narrow band above an interior square

12 December 2026

A Jordan curve may rise arbitrarily far above an interior square. Under the strip conditions below, a single horizontal band controls whether the large squares can escape through the top. The proof uses mod-two degree. It requires no regularity of the boundary or control of the area primitive.

For the L of column heights $(2,7)$ this gives a sharp finite-error result. Among all Jordan curves registered within coordinate error $0<e\le1/4$ of the L, the infimum of the largest inscribed side is
$$
\boxed{(2-2e)/\sqrt2.}
$$
At zero error the reference maximum is $2$. The limit as $e\downarrow0$ recovers the robust size from [v337](v337-terrain-component-degree.md). The result complements the spectral calculation in [v405](v405-tower-spectrum.md).

## 1. A sufficient condition for arbitrary Jordan curves

Let $K$ be a Jordan curve together with its bounded complementary domain. In some orthonormal frame suppose that

1. The open square $(0,w)^2$ lies in the interior of $K$, with $w>0$.
2. $K\subset[-l,w+r]\times[-b,\infty)$, where $l,r,b\ge0$. Write $\lambda=\max(l,r)$ and require $\lambda+b<w$.
3. For some $0<c<w-\lambda$, the portion of the boundary in the **closed** horizontal band
   $$
   w+c\le y\le w+c+l+r
   $$
   has horizontal span at most $w$. An empty band passes. Take the span over the entire band, including all its components.

**Theorem 406.1.** The boundary inscribes a square of side at least $w/\sqrt2$, with lowest ordinate at most $c$. If the band span is strictly less than $w$ or the band is empty, the region used below has geometric square degree one modulo two. At equality the conclusion allows a square on its boundary.

The same band bound holds for $K$ itself. At any height the leftmost and rightmost points of a nonempty compact section of $K$ are boundary points. This argument does not require connected horizontal sections. In particular, if $l=r=0$ the band condition holds automatically for any $0<c<w$, regardless of the height of $K$.

### Two ways a square might leave

Consider any four square corners in $K\setminus(0,w)^2$. Their horizontal and vertical spans coincide. Denote the common span by $d$ and the minimum coordinates by $a,m$. Label the corners in counterclockwise order as
$$
 B=(a+v,m),\quad R=(a+d,m+v),\quad
 T=(a+u,m+d),\quad L=(a,m+u),
 \qquad u,v\ge0,\quad u+v=d .
$$
This includes axis-aligned squares. The squared side is $u^2+v^2\ge d^2/2$.

**Size.** Suppose $d>\lambda+b$ and $m\le c$. We claim $d\ge w$.

* If $m\le0$ and $d<w$, all four points lie below $w$. They must be in the bottom strip $y\le0$ or in the side strips $x\le0$ and $x\ge w$. They cannot use both side strips. Reflecting if necessary, suppose only the bottom and left strips are used. Then $R_x=a+d>0$, so $R_y\le0$ and $v\le b$. Also $T_y=m+d>0$, so $T_x\le0$ and $u\le l$ (or $u\le r$ after reflection). This contradicts $d>\lambda+b$.
* If $0<m\le c$, then $B$ is in a side strip. By reflection take $B_x\le0$. Thus $v\le l$ and $0<R_y\le c+\lambda<w$. Since $R_x=a+d>0$, we have $R_x\ge w$. In fact $u=R_x-B_x\ge w$.

**Height.** On $m=c$ the second case gives two high vertices $L,T$ separated horizontally by $u\ge w$. Their ordinates are between $c+w$ and $c+d\le c+w+l+r$. Hence a square on this face needs the entire allowed band span. In particular the two points cannot both belong to the interior of $K$, because then a small horizontal extension would increase the span.

![Narrow and equality cases for the horizontal band, with actual inscribed squares](figures/v406-strip.svg)

Both examples have $w=1$, $l=1/10$, $r=b=0$ and $c=7/20$. On the left the band spans only $1/2$. On the right the square with $u=1,v=1/10$ has $m=c$ and contacts both extremes of the band.

### Degree transfer

Let $f_0,f_1$ be the signed distances to the boundaries of $[0,w]^2$ and $K$, respectively, negative inside. Interpolate $f_t=(1-t)f_0+tf_1$. All point zeros stay in $K\setminus(0,w)^2$ by the signs. Above $w$, a zero for $t<1$ must lie in the **interior** of $K$, since $f_0>0$ there.

Use the geometric square bundle from [v313](v313-half-turn-degree.md). Its variables are center, positive side and angle modulo a quarter turn. Evaluating $f_t$ at the four corners gives a rank-four section, with cyclic permutation on changing the initial corner. This counts each physical square once. The mod-two degree is the parity of the zero count after a small transverse perturbation with the boundary kept zero-free. Fix any $\lambda+b<d_0<w$ and take the open region
$$
 d>d_0,\qquad m<c .
$$
Truncate the center and side at large bounds beyond all squares in $K$. The size calculation excludes zeros at $d=d_0$. The height calculation excludes them at $m=c$ for $t<1$. If there is a zero there at $t=1$, it already gives the asserted square.

Otherwise the boundary stays zero-free. At $t=0$ every inscribed square spans the full width and touches the bottom, as in [v342](v342-unmarked-components-and-square-frames.md). All are in this region. Its degree is odd by the half-turn theorem of v313 applied to the centered reference square at any side cutoff in $(0,w/\sqrt2)$, followed by excision to the common zero set. Homotopy invariance gives a zero at $t=1$. The size calculation gives $d\ge w$ there. This proves the theorem. $\square$

## 2. Finite registered perturbations

A registration pairs boundary points using parametrizations of the two Jordan curves. Measure the maximum coordinate error in the chosen axes. Suppose the reference contains the open square $(X,X+W)\times(Y,Y+W)$. Let $l_0,r_0,b_0$ be the margins from that square to the left, right and bottom of the reference bounding box.

For error at most $e<W/2$, the open square inset by $e$ on each side remains inside by winding. The straight homotopy between paired boundary points avoids every point of this smaller open square. Translate its lower left corner to the origin and use
$$
 w=W-2e,\qquad (l,r,b)=(l_0,r_0,b_0)+(2e,2e,2e).
$$
For a proposed $c$, clip the reference boundary to the band
$$
 [Y+W+c-2e,\ Y+W+c+l+r].
$$
These endpoints include the vertical registration error in both directions. If the clipped set is empty or its span plus $2e$ is at most $w$, the third hypothesis holds. Check the two strict inequalities of Theorem 406.1 as well. The resulting lower bound is $(W-2e)/\sqrt2$. A passing choice also works with the same $c$ when $e$ decreases, since the reference band and margins shrink while $w$ grows.

**A square with an unrestricted upper part in a narrower strip.** Suppose the reference contains $(0,W)^2$, stays in $[0,W]\times[0,\infty)$, and all points above $W$ have horizontal span at most $B<W$. Take
$$
 e<W/6,\qquad 4e\le W-B,\qquad 2e<c<W-4e .
$$
The clipped band starts strictly above $W$, and $B+2e\le W-2e$. Hence the bound holds independently of the height or length of the upper part. The general theorem also allows the curve to widen again above the tested band.

**Example with a wider top.** Join a $4\times4$ base to $[0,4]\times[8,30]$ by $[1,3]\times[4,8]$. With $e=1/2,c=3/2$ the reference band is $[9/2,15/2]$. Its horizontal span is $2$, so every such redraw inscribes a square of side at least $3/\sqrt2$. The top rectangle can extend arbitrarily high. On the [v334 glued witness A](v334-two-terrain-gluing.md), the core $[0,7]^2$, $e=1/4$ and $c=3/4$ instead give side at least $13/(2\sqrt2)$.

## 3. Sharpness for the L with heights $(2,7)$

Use the right-hand tower of [v337](v337-terrain-component-degree.md). The preceding corollary with $W=2,B=1$ gives the lower bound through $e=1/4$, including equality. For the converse fix $0<\delta<e$. Inset the base to $[\delta,2-\delta]^2$, keeping the tower over $[1,2-\delta]$ with top at $7$. Linear registration on corresponding edges costs at most $\delta$. In coordinates relative to the new lower left corner the base has side $S=2-2\delta$ and the tower occupies the right half. Apply the shear
$$
 (x,y)\longmapsto (x+t y,y),\qquad 0<t<(e-\delta)/7 .
$$
This stays within the allowed error.

We show that as $t\downarrow0$ the limsup of the largest side is at most $S/\sqrt2$. Otherwise by compactness a sequence would limit to a larger square on the unsheared inset L. By the elementary census in v405, the tower squares have side $S/2$. The only remaining possibilities are a tilted base square or the axis-aligned base square.

* For a tilted limit, all four contacts are interior to the base, right wall, exposed roof and left wall. Indeed the roof contact at the tower foot would give side exactly $S/\sqrt2$. For nearby squares write the first side as $(u,v)$ from bottom to right. Bottom and roof impose $u+v=S$. The wall coordinate $X=x-ty$ differs by $S$ between right and left contacts, so $u+v+t(u-v)=S$. Hence $u=v$ and the side is $S/\sqrt2$.
* Near the axis square write the lower left point as $(p,h)$ and the lower edge as $(d,k)$ with $d$ near $S$ and $k$ near zero. The upper right point is on $X=S$. The lower right has $X=S+k+td\le S$, whence $k<0$. Thus $h\ge-k>0$, forcing the lower left onto $X=0$. The upper left stays on the left wall or exposed roof, so $h+d\le S$. But the upper right then has $X=d-k-t(d+k)<d-k\le d+h\le S$, a contradiction.

Letting $\delta\uparrow e$ proves the matching upper infimum. This argument only uses the polygonal geometry of v405. The same proof works for any height greater than the base side with a half-width tower at one end, adjusting the shear budget to the height.

## 4. Reproducible checks

The [rational checker](../code/strip_square_v406.py) verifies simplicity, the open core by winding and edge clipping, both strict inequalities and the horizontal span of the closed band. It accepts oblique rational edges. The grid search tries integer origins at the recorded interior side $i$, four quarter turns and positive cuts in steps of $1/2$. At coordinate error $1/16$ a success guarantees side at least $(i-1/8)/\sqrt2$, and yields the robust floor $i/\sqrt2$ as the error decreases.

| [v341 sample](v341-ledge-and-component-certificates.md) | Rows | Strip successes | Among successes, no v342 frame at target |
|---|---:|---:|---:|
| Single terrain | 282 | 101 | 30 |
| Glued terrains | 194 | 15 | 8 |

The comparison uses the [v342 square-annulus ledger](../results/v342/square-frames.csv). All 476 rows already had separate qualitative component certificates in v341. Blank fields in the [new ledger](../results/v406/strip-frames.csv) mean this search is inconclusive. The [tests](../tests/test_strip_square_v406.py) also exhaust the inscribed-square charts of six rational inset shears. The degree argument and the limiting sharpness proof are analytic.

~~~sh
python code/strip_square_v406.py | diff - results/v406/strip-frames.csv
python tests/test_strip_square_v406.py -v
~~~

The remaining geometric problem is to find a suitable core and a band on broader classes of curves. A large interior square alone does not supply the three margins or the band condition.
