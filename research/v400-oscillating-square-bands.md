# v400. Four shrinking squares per scale at an oscillating cusp

Benjamin John Schulz research program · working proof for review

A Jordan curve of horizontal span one has infinitely many genuine, isolated squares accumulating at a single cusp. Both arms oscillate there. At each sufficiently small dyadic scale there are exactly four graceful squares, one at a local maximum of the gap and three at a local minimum. The degree of the full band is zero modulo two. Cutting the same band between its two groups gives odd degree on each part. Above the fixed **side length** $1/2048$ there are exactly three graceful squares, all regular. Explicit polygonal approximations retain all three.

This example distinguishes choosing one scale where degree survives from asking for the parity above a moving cutoff to settle down as the cutoff tends to zero. The latter can fail even for a finite-length curve with tame polygonal pieces away from one point. All counts below are of geometric squares without a distinguished first corner. A graceful square follows the counterclockwise order on the positively oriented curve.

## 1. A sign test for degree on two graph arms

Write $G<F$ for the lower and upper graphs, with common Lipschitz bound $L<1$. The lower graph runs to the right on the counterclockwise boundary. For a square confined to the two arms there must be two consecutive contacts on each. Three on one graph would require two perpendicular secants of slope magnitude less than one. Use the unique left contact $A$ on the lower graph to fix the cyclic labelling. Write $A=(x,G(x))$, $B=A+(u,v)$, $D=A+(-v,u)$, $C=B+(-v,u)$. The opposite rotational choice cannot take the left lower contact to the upper arm, since its vertical change would be $-u$, whereas the gap is positive and changing the upper abscissa by $|v|\le L u$ can cost only $L^2u$.

Extend the graphs constantly past their endpoints when solving the equations, and count roots only when their contacts lie on the specified pieces. Tao's three-corner construction gives the unique fixed point
$$
(u,v)=T_x(u,v)=\big(F(x-v)-G(x),\ G(x+u)-G(x)\big).
$$
The sup-norm contraction factor is $L$. If $g=F-G$ and $g(x)>0$, then $|v|\le L|u|$, $|u-g(x)|\le L^2|u|$ and
$$
0<g(x)/(1+L^2)\le u\le g(x)/(1-L^2).
$$
The remaining test is the height difference
$$
R(x)=F(x+u-v)-F(x-v)-v .
$$
Its zero means that the upper and lower secants spanning the same horizontal distance $u$ have equal slope. The relative displacement between them has already been enforced. [Tao, *An integration approach to the Toeplitz square peg problem*, equations (3.4)–(3.9)](https://arxiv.org/abs/1611.07441)

**Band lemma.** On a compact interval $[p,q]$ of lower anchors, suppose all three constructed contacts and the prospective fourth abscissa are interior to the assigned graph patches, $u>0$, and $R(p)R(q)\ne0$. The mod-two square degree in this two-on-each-arm chart is one exactly when $R(p)$ and $R(q)$ have opposite signs. No differentiability or simple-root assumption enters this statement.

Indeed take coordinates $x,u,v,e$ with upper-right abscissa $x+u-v+e$. The equations are $e=0$, $(u,v)-T_x(u,v)=0$ and $F(x+u-v+e)-G(x)-u-v=0$. These are invertible linear combinations of the usual four square residuals in these graph coordinates. On a small product tube about the fixed-point path, first homotope the last residual linearly to $R(x)$. It agrees at every zero of the other three. Then replace $T_x$ by its convex interpolation with the constant fixed point $(u(x),v(x))$. The contraction still has precisely that fixed point. There is no boundary zero in either homotopy. The three transverse coordinate equations have unit mod-two degree and the remaining scalar degree is the endpoint-sign test. This also handles continua of roots. The lemma concerns anchor intervals. Identifying their degree with the degree in a **physical size interval** needs a separate size estimate and exclusion of other contact patterns.

## 2. The curve and the localization estimate

Put $k=1/1024$, $a=1/16$, and let $b=2^{-j}$ for $j=1,2,\ldots$. Define a centerline $h$ and a positive half-width $w$ on each $[b,2b]$ by linear interpolation at the following points.

| $x/b$ | $1$ | $5/4$ | $3/2$ | $7/4$ | $2$ |
|---|---:|---:|---:|---:|---:|
| $h(x)/(ab)$ | $0$ | $1/4$ | $0$ | $-1/4$ | $0$ |
| $w(x)/(kb^2)$ | $1$ | $5/2$ | $9/4$ | $2$ | $4$ |

The pieces match across scales. Put $h(0)=w(0)=0$, take $F=h+w$, $G=h-w$, and close the graphs by the vertical cap at $x=1$. The slope magnitudes are at most $a+8kb<1/8=L$. The curve is simple. The tip has quadratic narrowing and both arms have secant slopes approaching $+a$ and $-a$ on intervals arbitrarily close to it. In particular the directions on the two arms overlap and no single monotone linear projection works across the tip.

For an anchor $x\in[b,2b]$ all four abscissae in Section 1 differ from $x$ by at most
$$
(1+L)u\le 8kb^2/(1-L)=b^2/112 < b/100 .
$$
Only two changes of slope per shell can support a root. They are $5b/4$ (peak) and $7b/4$ (trough). Away from these turns the two chord slopes are distinct: on a single piece the width slope is nonzero; at a dyadic seam the centerline has slope $+a$ on both sides and the width slopes are positive on both sides. The midpoint is no change of slope. The footprint above can never cross two turns. Consequently every two-arm root is within $b/100$ of one of its own shell's turns. Near the outer endpoint use this exclusion only for genuine contacts inside the graphs. The two turning neighborhoods themselves are interior.

In the peak neighborhood $w(x)/(kb^2)$ differs from $5/2$ by at most $8/100$; in the trough neighborhood it differs from $2$ by at most $8/100$. Since the side $s=\sqrt{u^2+v^2}$ lies between $2w(x)/(1+L^2)$ and $2w(x)\sqrt{1+L^2}/(1-L^2)$, we have the strict separations
$$
\begin{array}{ll}
3kb^2<s< (9/2)kb^2 &\text{at the trough},\\
(9/2)kb^2<s<6kb^2 &\text{at the peak}.
\end{array}
$$
The open bands $(3kb^2,6kb^2)$ for successive shells are disjoint. The loss near the seam cannot import a neighboring shell's turn because the footprint is less than $b/100$.

## 3. Counting every square at a turn

Write $f_-,f_+$ for the upper slopes on the left and right of a turn, and $g_-,g_+$ for the lower slopes. Set $z=kb$. The four abscissae of $A,B,D,C$ are strictly increasing as functions of the anchor $x$. Indeed the fixed-point vector has sup-norm Lipschitz constant at most $2L/(1-L)=2/7$ in $x$, by contraction and the $2L$ change in $T_x$ for a unit change in $x$. Even the abscissa $x+u-v$ increases by at least $3/7$ of the anchor increment. Each abscissa crosses the turn exactly once in the neighborhood of radius $b/64$, by the footprint estimate. Between crossing events the fixed point solves linear equations with determinant $1+f g>0$ for the active upper-left and lower-right slopes $f,g$. Thus $R$ is affine between events. At both ends of the neighborhood it has the single-piece sign of $f-g$.

The letters below name the corner exactly at the turn. Both $B,C$ pass before $A,D$ since $u>|v|$. At the $B$ event the lower chord is wholly on the left with $v=g_-u$; $C$ is then at offset $-v$ from the turn. At the $A$ event the lower chord is wholly on the right with $v=g_+u$; $D$ is then at $-v$. This determines the displayed order.

**Peak.** The slopes are $f_-=a+6z,\ g_-=a-6z,\ f_+=-a-z,\ g_+=-a+z$. Put $H=1+g_--g_+>1$.

| Event | $B$ | $C$ | $D$ | $A$ |
|---|---:|---:|---:|---:|
| $R/u$ | $f_--g_-$ | $f_- - g_-/H$ | $f_+ - g_+/H$ | $f_+-g_+$ |
| Sign | $+$ | $+$ | $-$ | $-$ |

For instance at $C$ the lower chord crosses the turn with right-hand portion $v$, so $v=g_-(u-v)+g_+v$. At $D$ its left-hand portion is $-v$, giving $v=g_-(-v)+g_+(u+v)$. All event signs are strict even in the outermost shell. There is exactly one simple root, between $C$ and $D$.

**Trough.** Now $f_-=-a-z,\ g_-=-a+z,\ f_+=a+8z,\ g_+=a-8z$ and $\Delta=f_+-f_-=2a+9z$. At $B$ the upper chord has right-hand fraction $-g_-$; at $A$ it has left-hand fraction $g_+$.

| Event | $C$ | $B$ | $A$ | $D$ |
|---|---:|---:|---:|---:|
| $R/u$ | $-2z$ | $-2z+(a-z)\Delta$ | $16z-(a-8z)\Delta$ | $16z$ |
| Sign for $j\ge2$ | $-$ | $+$ | $-$ | $+$ |

The $B$ value is positive throughout $0<z\le1/2048$, since $(a-1/2048)2a>2/2048$. For $j\ge2$, $(a-8/4096)2a>16/4096$ proves the negative sign at $A$. For $j=1$, substitution of $z=1/2048$ gives a strictly positive $A$ value. This yields exactly three simple roots at the trough in every inner shell, and exactly one in the outer shell. The single-piece signs on the outside match the first and last event signs, so no further roots occur there.

Every root is strictly between events. The four vertices are therefore in open edges and the chart is linear with an isolated zero, hence regular. All are graceful because the upper square side is the counterclockwise quarter-turn completion of the rightward lower side. Each full inner band has four roots of total mod-two degree zero. The peak and trough subbands separately have odd degree.

## 4. Closing the curve and the physical cutoff

The entire curve has $|y|\le a/8+k$, so an inscribed square has horizontal span equal to its vertical span and at most $2(a/8+k)<1/8$. Any square touching the cap therefore lies strictly in $x>7/8$, where both graphs are affine. Extending these two terminal lines back to their intersection at $x=3/4$ gives a triangle with cap endpoints $(1,\pm k)$ and third vertex $(3/4,-a/4)$. Its lower cap angle is obtuse since the lower graph has positive slope $a-4k$. The other angles are acute.

An obtuse triangle has exactly one boundary-inscribed square. Some side of the triangle contains two square contacts. These form a square side because a supporting line cannot contain a square diagonal. For a triangle base of length $t$ with altitude $H$, the opposite square side must be a parallel slice at height $s$ of length $t(1-s/H)=s$. Its endpoints project onto the base precisely when the apex projects onto the base segment, as is seen by linear interpolation toward the apex. Only the base opposite the obtuse angle qualifies. Both feet are strictly interior there. The triangular square touches the cap, and its horizontal span is at most the triangle's vertical span $a/4+k<1/8$, so it is also on the original terminal pieces. All cap squares are thus accounted for.

Here $t=\sqrt{1+(a+4k)^2}/4$, the area is $k/4$, and the cap square has side $kt/(2t^2+k)>3k/2$ (use $1/4<t<0.26$). It is regular by isolation on its affine open-edge chart. It is graceful by convexity and the traversal order of the terminal pieces.

**Fixed-cutoff degree.** Above side $k/2=1/2048$ there are exactly three graceful squares: the cap square and the two outer-shell squares. Every inner-shell square has side $<6k/16<k/2$. Thus the degree above the cutoff is one modulo two, by the three regular roots. This calculation does not need a generic global polygon count. Compactness gives stability: in the cyclically unlabelled ordered four-parameter space take the region where the target quadruple has diameter $>\sqrt2\,k/2$. The physical cutoff has no square, and parameter collisions cannot support a positive-size square. The square residual has a positive margin on the compact boundary. The degree persists for all sufficiently small registered perturbations. In particular one can shrink the size threshold by any fixed positive amount and retain an existence bound on sufficiently close curves.

**Explicit approximations.** For $e=2^{-N}\le1/8$ replace both arms on $[0,e]$ by line segments from the origin to their existing endpoints. These simple finite polygons converge in the parameterization by abscissa on each arm and by height on the cap. Their centerline on $[0,e]$ is zero and their half-width there is $kex$. They have the same three squares above the same cutoff for every such $N$. Indeed cap squares are unchanged by the height estimate. For a two-arm anchor $x\le2e$, the width is at most $4ke^2$ so the side is less than $9ke^2<k/2$. For $x\ge2e$, use $w(x)\le4kx^2$ and $|v|\le 8Lkx^2/(1-L^2)<x/2$. The four abscissae stay above or at $e$, where the graphs agree. This argument applies also at the seam, with no uniform lower bound on the shortest polygon edge.

**Parity need not stabilize at zero.** At cutoff $3kb^2$ for $j\ge2$, the number strictly above is $3+4(j-1)$, which is odd. At cutoff $(9/2)kb^2$, the count is $3+4(j-2)+1$, which is even. Both sequences of cutoffs decrease to zero, all walls are free of squares, and each count is finite. Consequently a limiting parity as physical size goes to zero cannot be assumed in general. This is compatible with a fixed-scale noncollapse theorem. Each turn yields an individually nonzero local degree, so a small deformation cannot simply erase its squares within an isolating neighborhood with clear boundary. Combining both turns restores even parity.

## 5. What the lemma offers for the general problem

On graph patches with $L<1$, two signs on anchor walls determine the total local degree even if the interior contains many square families. For a polygonal tip whose first two outgoing graph segments have distinct slopes $f>g$, the inner wall sign is positive sufficiently close to the tip: $R/u=f-g$ there. The construction stays on the segments since the upper-left abscissa is $x(1+g^2)/(1+fg)>0$ on their affine extensions. Thus a positive outer sign can certify even degree below that anchor without resolving all the smaller roots. To transfer such a certificate to a **size** cutoff on a mixed curve, one must still separate the scale ranges on the anchor walls and account for squares using the rest of the curve. Sections 2 and 4 do both for this example. Arbitrary Jordan curves may admit no two-graph coordinates at a putative collapse point.

**Computing degree at a physical wall even when bands overlap.** There is a planar version of the sign test. On any compact three-corner path as in Section 1 form
$$
Z_c(x)=(u(x)^2+v(x)^2-c^2,\ R(x)).
$$
Assume $Z_c$ misses the origin and its endpoints miss the closed positive horizontal ray. Close the path by any connector in the complement of that ray. Then its winding about zero, modulo two, equals the two-arm degree above side $c$ on the given anchor interval. For simple transverse crossings of the ray, each crossing is one zero of $R$ with side $>c$. In the continuous case the compact path has positive distance from the origin. Approximate the path uniformly by a polygonal path transverse to the ray, keeping its endpoints in the slit plane. The winding is unchanged. For a direct justification that the degree is unchanged as well, the original scalar zeros with positive first coordinate form a compact set separated from all other zeros and from the endpoints. Cover it by a finite union of disjoint intervals with nonzero residual at the endpoints and strictly positive first coordinate throughout. On the remaining compact set no new positive-ray intersection can occur under a sufficiently small perturbation, since its image misses the closed ray. The scalar degree on each selected interval is its endpoint-sign change. This proves the formula even with infinitely many wall approaches or a continuum of square roots. A tip endpoint with $s=0<c$ may first be trimmed, since continuity keeps a whole initial interval to the left of the ray. Only the interior graph contacts counted by the path are included.

The remaining research question is geometric. Can one force the required winding, or combine the windings of several charts, when a cusp has overlapping size ranges and squares can also use other parts of the curve? The planar formula computes a chart contribution once the curves and the cutoff are given.

[Previous cusp results in v399](v399-oscillating-cusp.md) · [Independent rational chart census](../code/cusp_band_v400.py)

Run the two commands from the repository root.

~~~sh
python code/cusp_band_v400.py
python tests/test_cusp_band_v400.py -v
~~~
