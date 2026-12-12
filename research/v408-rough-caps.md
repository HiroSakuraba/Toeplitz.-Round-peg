# v408. Sharp stability for a square with a rough cap

12 December 2026

The sharp formula for the L in [v406](v406-square-in-a-strip.md) extends to an infinite-dimensional family. The upper part may have arbitrary height, infinite length and overhangs. Its attachment point and its overall width play different roles.

## 1. The family and the sharp bound

Start with the square $[0,W]^2$. Replace the roof segment from $(W,W)$ to $(a,W)$ by a simple continuous arc between those endpoints, meeting the retained boundary only at its endpoints. Require
$$
 W/2\le a<W,\qquad W-B\le x\le W,\qquad y\ge W,\qquad B\le W/\sqrt2
$$
on the arc, where $B$ can be taken to be its horizontal span. Allow reflections and rigid changes of the coordinate frame, measuring all errors in that frame.

**Theorem 408.1.** Let $M(\Gamma)$ be the largest inscribed square side on a Jordan boundary, with zero used for the empty spectrum. Over all Jordan redraws registered to this reference with coordinate sup error at most $e$,
$$
 \boxed{\inf_{\Gamma} M(\Gamma)=(W-2e)/\sqrt2}
 \qquad\text{if }0<e<W/6,\quad 4e\le W-B .
$$
At error zero the maximum is $W$. A registration uses homeomorphic parametrizations, so the guarantee includes redraws with very fine folds. The formula describes an infimum without asserting attainment.

![Cap reaching beyond the midpoint and the two connectors after lifting](figures/v408-overhang.svg)

For the illustrated arc through $(8,8),(7,15),(3,18),(6,8)$ we have $a=6$ and $B=5$. At error $3/4$ the exact infimum is $13/(2\sqrt2)$. For an arc confined to the right half the entire range $0<e\le W/8$ is always available. For a narrow cap the range can be larger.

**Lower bound.** The open base square is inside by winding, since one can return the arc to the original roof in the half-plane $y\ge W$. The upper portion lies in a strip of width $B$. Apply Section 2 of v406 with $c=W/2-e$, which lies strictly between $2e$ and $W-4e$. The inequality $B+2e\le W-2e$ includes equality. This proves the lower bound on every redraw.

## 2. A matching construction

Fix $0<\delta<e$. Inset the base by $\delta$ on each side. Write $S=W-2\delta$ and $A=aS/W$. Relative to the new lower left corner, move the arc by
$$
              (x,y)\longmapsto (Sx/W,\ S+y-W+\eta)
$$
for small $\eta>0$. Join its endpoints to $(S,S)$ and $(A,S)$ by vertical segments of length $\eta$. The new arc starts and ends at its lowest level. Thus the two connectors meet it only at their respective endpoints and the result is Jordan. The lift ensures precise local geometry at both attachment points even if the original arc immediately turned inwards.

The coordinate error is at most $\delta+\eta$ if the two corresponding parameters on the original arc may pause. Such a correspondence uses a continuous nondecreasing degree-one map on the parameter circle. Interpolate its lift slightly toward the identity to obtain a strictly increasing homeomorphism. Uniform continuity of the reference makes the additional error arbitrarily small. Choose $\eta<e-\delta$ and then apply the shear $(x,y)\mapsto(x+ty,y)$ for sufficiently small $t>0$. Bounded height ensures the total cost is strictly below $e$.

**Limits on the unsheared curve.** We claim
$$
                      \limsup_{t\downarrow0} M(\Gamma_t)\le S/\sqrt2 .
$$
Otherwise compactness gives a limiting square of larger side. A square with all vertices at or above $S$ has horizontal span at most $BS/W\le S/\sqrt2$. This includes bottom contacts on the exposed roof. For a tilted square its lowest vertex is between the two horizontal extremes, both higher. For an axis square the lower pair lies below the upper pair at the same abscissas. The side cannot exceed the horizontal span.

Below $S$, a tilted square can have its lowest vertex only on the baseline, since it lies strictly between the horizontal extremes. Its vertical span equals its horizontal span, at most $S$. Its highest point lies strictly between the outer walls, so has height $S$. The four contacts in order are
$$
         (S-u,0),\quad(S,S-u),\quad(u,S),\quad(0,u),
                     \qquad 0<u\le A.
$$
An axis square starting at positive height below $S$ would span both walls and require an upper contact above the left wall. If it starts on the baseline, its side must be $S$. A top pair below $S$ would have to span both walls. Only two kinds of limit remain.

## 3. Why neither larger limit survives

**Tilted limit.** For nearby squares write the side from bottom to right as $(p,q)$, with $(p,q)\to(u,S-u)$. The bottom stays on the baseline and the lateral contacts stay on the two sheared walls. Their wall coordinate $X=x-ty$ differs by $S$. The top contact is on the exposed roof or the connector at $A$. Hence
$$
                  p+q+t(p-q)=S,\qquad p+q\ge S .
$$
When $u<A$ the top contact stays on the roof, giving equality in the second relation and forcing $p=q$. When $u=A$, the relations give $p\le q$, so $u\le S/2$. But $A\ge S/2$. In either case the limiting side is exactly $S/\sqrt2$. This is where the location of the attachment matters.

**Axis limit.** Write the lower left point as $(p,h)$ and the lower edge as $(d,k)\to(S,0)$. The upper right point stays on the right wall or its connector, where $X=S$. Thus the lower right point has $X=S+k+td\le S$, forcing $k<0$. Since $h\ge-k>0$, the lower left point must have $X=0$. The upper left lies on the left wall or roof, so $h+d\le S$. The upper right now has
$$
             X=d-k-t(d+k)<d-k\le d+h\le S,
$$
a contradiction.

This proves the limsup claim for each fixed inset and lift. Let $\delta$ tend up to $e$, choosing the lift and then the shear anew each time. This gives the upper bound and proves the theorem. $\square$

## 4. Checks and scope

The [replay](../code/rough_cap_v408.py) runs v406 on each reference. For $n=4,64$ it takes $\delta=e(1-1/n)$, $\eta=(e-\delta)/4$ and $t=(e-\delta)/(4H)$ where $H$ is the lifted height. It checks strict slack in the paused correspondence. On each resulting polygon the complete [v337 edge charts](../code/terrain_component_degree_v337.py) give the exact maximum squared side. A convex squared norm on a compact affine chart attains its maximum at a vertex.

| Cap on side 8 | $e$ | Sharp squared floor | Largest squared side at $n=64$ |
|---|---:|---:|---:|
| Narrow rectangular | $5/4$ | $121/8$ | $502681/32768$ |
| Sloping triangle | $1$ | $18$ | $37249/2048$ |
| Overhang | $3/4$ | $169/8$ | $697225/32768$ |

All six [exact examples](../results/v408/rough-caps.json) have largest squared side $(8-2\delta)^2/2$. The proof only needs the limsup. An attachment left of the midpoint allows a larger tilted limit in the connector argument. A broader cap could itself carry larger squares.

~~~sh
python code/rough_cap_v408.py | diff - results/v408/rough-caps.json
python tests/test_rough_cap_v408.py -v
~~~
