# v414. A large square across a central strip

12 December 2026

Consider a continuous Jordan curve in the closed square $[0,S]^2$. It may enter the box from any direction, fold infinitely often and have infinite length. Put a frame of thickness $e$ inside the four walls and allow an entire additional vertical strip $a\le x\le b$. Assume $0\le e<a\le b<S-e$. Equivalently, the two open rectangles
$$
 (e,a)\times(e,S-e),\qquad (b,S-e)\times(e,S-e)
$$
are free of boundary. Require both rectangles to be inside the curve. Given avoidance, it suffices to check their midpoints.

**Theorem 414.1.** If $\min(a,S-b)>3e$, the curve inscribes a square of side at least
$$
                         (S-2e)/\sqrt2 .
$$
There is no restriction on the number, depth or mutual separation of folds in the central strip. Only vertices must touch the curve.

The size estimate in [v413](v412-v413-mergers-and-collapse.md) used the closest nonincident edges. Here the width of a single notch can tend to zero with a fixed error allowance. The two occupied rectangles serve a different purpose from the cells in [v308](v308-deep-dents-and-square-parity.md). We work near full box span, where a central contact forces two other contacts onto opposite walls.

## 1. A gap at large spans

For a rectangle let $X,Y$ denote its horizontal and vertical spans, and $D=\max(X,Y)$. Let $K\ge1$ bound its long-to-short side ratio. Put
$$
 B=\max(b,S-a)+Ke,\qquad F=S-2e.
$$
Assume $KB<F$. For **any** rectangle with all four corners in the allowed region,
$$
 D\le KB\quad\text{or}\quad D\ge F.                         \tag{1}
$$
In the second case every corner with $a\le x\le b$ is a top or bottom extremum, so it satisfies $y\le S-F/K$ or $y\ge F/K$.

**Proof.** With a suitable cyclic labeling starting at a bottom vertex, write the vertices relative to the lower left of their bounding box as
$$
 (kv,0),\quad (u+kv,v),\quad (u,v+ku),\quad (0,ku),
 \qquad u,v\ge0,\quad 1/K\le k\le K.
$$
Here $X=u+kv$, $Y=v+ku$, so each span is at most $K$ times the other. Suppose $D>KB$. Then both spans exceed $B$.

If a vertex has central abscissa, its distance from each vertical side of the bounding box exceeds $Ke$. For example the left extent is at most $S-X$, giving distance at least $a+X-S>Ke$. Thus the vertex is top or bottom, with both $u,kv>Ke$. Consequently $v,ku>e$. The left and right extrema are farther than $e$ from the horizontal walls and lie strictly outside the central strip in opposite directions. They must be in the left and right frame strips. This gives $X\ge F$ and the asserted restriction on the central vertex.

Otherwise all four corners lie in the outer frame. If $D<F$, they cannot meet both opposing vertical strips or both opposing horizontal strips. After reflections they lie in the union $x\le e$ or $y\le e$. The right and top extrema then give $v,u\le e$, respectively. Hence $D\le(1+K)e\le B$, a contradiction. This proves (1), including axis-aligned rectangles.

## 2. Why the large square degree is odd

Set $K=1$ for Theorem 414.1. More generally under $KB<F$ fix any cutoff $KB<T<F$. Count counterclockwise square placements on four source parameters above span $T$, modulo cyclic shifts. All source orders are allowed. The mod-two degree is one.

To see this, deform the curve to the square boundary **as maps of a circle** inside the allowed region. Take one point in each open rectangle. The given Jordan curve and a large concentric outer square bound a closed annulus by planar Schoenflies. Its parametrization gives a homotopy avoiding both points, choosing matching orientations. Clip coordinates to $[0,S]$. Clipping exterior points lands on the wall, so neither point is introduced. In each open rectangle project radially from its omitted point to its boundary, fixing the rest of the box. This is continuous on the punctured box and fixes the original curve. The outer square clips to a once-around traversal of the box boundary, possibly pausing at corners. Interpolate lifts of the boundary parameter to remove pauses.

Use the rank-four section of [v407, Section 2](v407-four-ray-degree.md) obtained by evaluating four points modulo the linear subspace of square placements including collapse. The horizontal or vertical range, and hence $D$, is continuous on arbitrary tuples. Formula (1) prevents cutoff zeros throughout the homotopy. Positive squares have distinct parameters even for intermediate maps with self-intersections. Compactness removes a collar of all parameter collisions, so the cyclic quotient is free near the counted zeros. Mod-two degree is invariant there.

The reference box has odd total degree by [v413, Section 3](v412-v413-mergers-and-collapse.md) at zero error. Its gap lemma gives span $S$ for every positive square there. Thus the degree above $T$ on the target is odd. A square of span at least $F$ has side at least $F/\sqrt2$. This proves the theorem.

## 3. A uniform tube for deep narrow notches

Take a side-100 square with a rectangular notch cut down from its roof. The mouth is any positive-width subinterval of $[48,52]$ and its floor has any height strictly between 0 and 100. Allow **two units of registered error in each coordinate**, including at the corners. In the frame $[-2,102]^2$ the resulting parameters after translation are
$$
 S=104,\qquad e=4,\qquad [a,b]=[48,56].
$$
The two open cells remain interior by winding during straight interpolation. Every such Jordan redraw therefore has a square of side at least $48\sqrt2$, even if the notch width and the thickness of the material below the notch are both arbitrarily small. The same proof permits many cuts in that interval. For an unregistered curve simply check the two cell conditions directly.

For $K=3/2$ we have $B=62$, $KB=93<96=F$. If the notch floor is at most 50, a registered image of a wall point at height 50 lies in the central strip with translated ordinate in $[50,54]$. This point cannot be used by **any** rectangle above the cutoff in this ratio range, since $F/K=64$. That exclusion will distinguish the two rectangles of [v415](v415-paired-rectangles.md).

[Exact polygon checker](../code/central_strip_v414.py) · [Tests](../tests/test_central_strip_v414.py)
