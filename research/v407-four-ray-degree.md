# v407. Four rays and a large inscribed square

12 December 2026

Let a Jordan curve $\Gamma$ enclose the open disk of radius $r>0$ about $O$. We give a directional condition for an inscribed square of side **at least $\sqrt2 r$**. It allows long excursions in several directions simultaneously. A second test counts crossings when the directional condition fails. Neither test assumes smoothness, finite length, or a single intersection with each ray.

## 1. An angular extension of the disk test

**Theorem 407.1.** Look from $O$ at just the points of $\Gamma$ at distance **strictly greater** than $(1+\sqrt2)r$. If no two of their directions are $45^\circ$ apart, then $\Gamma$ inscribes a square of side at least $\sqrt2 r$ whose closed circumdisk contains $O$.

For example, beyond this radius allow four cones about the coordinate half-axes, each with half-angle strictly below $22.5^\circ$. Two directions in one cone differ by less than $45^\circ$, and directions in different cones differ by more. The curve can make many folded excursions inside these cones. The constant $\sqrt2$ in the size conclusion is sharp on the circle. Section 5 gives a different test for a square core, allowing full-width arms.

![The critical square and four long arms in separated directions](figures/v407-four-rays.svg)

**A checkable example.** Extend $[-1,1]^2$ to $\pm100$ along each axis by centered arms of width $1/2$. Every Jordan redraw with registered coordinate error at most $1/4$ encloses the open disk of radius $r=3/4$ by winding. The perturbed central box has radius at most $5\sqrt2/4<(1+\sqrt2)r$. Farther out, the transverse coordinate has absolute value at most $1/2$, giving half-angle less than $22.5^\circ$. The guaranteed side is $3\sqrt2/4$.

Even the reference fails [v406](v406-square-in-a-strip.md) in every orientation. Every projection has width at least $100\sqrt2$, while an interior square has side at most $\sqrt{202}$ by area. The strip hypotheses require a projection narrower than three times that side. The example also exceeds the concentric annulus tests of [v342](v342-unmarked-components-and-square-frames.md) by the same width and area comparison.

With no far points this is Matschke’s circular-annulus setting. The protected region below also appears in [v302](v302-connected-rough-rectangle-crossing.md). The argument here uses four individual radii to control its boundary. [Matschke, survey, Theorem 5](https://www.math.u-bordeaux.fr/~bmatschke/SurveyOnSquarePeg_extension14.pdf)

## 2. The geometry of the boundary

Translate $O$ to zero. For a square of center $C$ and circumradius $\rho$, call the region $|C|<\rho$ protected. In its closure at least one vertex has squared norm at most
$$
 |C|^2+\rho^2-\sqrt2\,|C|\rho\ \le\ \rho^2.
$$
Indeed, one of the four vertex directions from the center is within $45^\circ$ of $-C$ when $C\ne0$. Hence four contacts outside the open disk force $\rho\ge r$, which gives the asserted side.

On $|C|=\rho$, the origin lies on the circumcircle. Assume no contact is zero. Start just after the origin in counterclockwise circle order. Consecutive vertices seen from zero lie on **four successive rays separated by $\pi/4$**, by the inscribed angle theorem. Their radii $a,b,c,d$ obey
$$
 b=\sqrt2 a+d,\qquad c=a+\sqrt2 d.                       \tag{1}
$$
Rotate the first ray to the positive horizontal axis. Equality of the diagonal midpoints gives (1), and conversely the points at these radii form a counterclockwise square with the origin on its circumcircle. Indeed the first edge is $(d/\sqrt2,b/\sqrt2)$ and the next is its quarter turn. The first and third radius vectors are perpendicular, so their diameter circle passes through zero. There is one such starting vertex per geometric square, determined by the unique $225^\circ$ gap between consecutive rays.

**Proof of Theorem 407.1.** Use a positive parametrization, and move each point of the curve radially from the circle of radius $r$ to its actual location, preserving its direction and interpolating its radius linearly. Throughout the homotopy the radii stay at least $r$. By (1), a square on the boundary of the protected region would need both $b,c\ge(1+\sqrt2)r$. Before the final time both corresponding target radii would be strictly larger than this threshold, contrary to the hypothesis. At the final time a boundary square itself suffices. Otherwise the protected degree stays odd by the next paragraph. $\square$

**Why the starting degree is one.** Use the mod-two degree of the square equations on ordered parameter quadruples modulo cyclic shifts, as in [v342](v342-unmarked-components-and-square-frames.md). A convenient section is the tuple of four evaluated points modulo the linear subspace of translated, rotated and scaled counterclockwise squares, including collapse. This quotient has real rank four. The open condition
$$
 p_0\cdot p_2+p_1\cdot p_3<0
$$
is cyclically invariant and on squares is exactly $|C|<\rho$. Its closure contains no collapsed zero while the origin is avoided. Consequently repeated parameters can be removed with a uniform collar by compactness, leaving a free cyclic action. This also works for intermediate maps with self-intersections.

The initial radial map to the circle has winding one. Interpolate a lifted angle to the ordinary circle parametrization. Four distinct points on this circle cannot form a square on the boundary of the protected region. A small deformation to a centered noncircular ellipse has the same property by (1). Its single regular geometric square gives parity one. Indeed opposite points have the same ellipse quadratic form, forcing the center to vanish by two independent linear equations. The remaining equations for radius and angle are transverse at the diagonal directions because the axes differ.

## 3. A parity formula when long directions overlap

Use all four-tuples of boundary parameters, with no assumption about their order on the source. Let $Z$ consist of those for which each successive direction is the previous one rotated by $\pi/4$ counterclockwise, for the first three steps. On $Z$ put
$$
 H=(b-\sqrt2 a-d,\ c-a-\sqrt2 d).
$$
A zero of $H$ already gives the desired square. Otherwise define $k$ modulo two by counting a regularized inverse image of a fixed direction of $H$ on $Z$. More precisely, on $H\ne0$ take the four circle-valued functions given by the three successive direction ratios and $H/|H|$. Take their local mod-two degree over the value
$$
 (e^{i\pi/4}, e^{i\pi/4}, e^{i\pi/4}, \xi).
$$
Here the radii defining $H$ can be evaluated on all tuples. Since $Z$ is compact and avoids $H=0$, all the indicated inverse images stay in one compact subset of the domain, so the degree is independent of $\xi\in S^1$. For a continuous positive radial graph this is just the winding of $H(\theta)$ modulo two. There is no requirement that $Z$ be regular.

**Theorem 407.2.** When $H$ has no zero on $Z$, the protected square degree is
$$
                       1+k\pmod 2.
$$
In particular even $k$ suffices for the disk bound. This conclusion persists under sufficiently small registered perturbations, with the radius decreased by the Euclidean registration error. The same statement applies on any specified tube where the origin is avoided and the boundary equation (1) stays impossible throughout straight interpolation.

**Proof.** On the radial homotopy of Section 2, the only lateral boundary events are (1) at intermediate time $t$. The initial and final faces have no such event. In the unique starting label the angular equations stay fixed, and the remaining two equations are
$$
                  tH-\sqrt2(1-t)r(1,1)=0 .
$$
They require direction $(1,1)/\sqrt2$. On that ray the length equation has a unique solution $0<t<1$ with positive derivative in $t$. Thus the mod-two count of lateral events is $k$ by eliminating time.

Here are details ensuring that the event count uses the same multiplicity as the square degree. In the space of four nonzero planar points, take the four linear square equations and the scalar dot-product equation of Section 2. Together these five equations are a submersion at a boundary square, since translating the center radially changes the scalar at nonzero speed. In the starting label, the three angular differences and two radial equations are also a submersion by polar coordinates and their independent $b,c$ coefficients. They define the same smooth submanifold locally. Both counts are therefore pullbacks of its mod-two normal class. Equivalently one can switch defining coordinates in a small normal neighborhood by an invertible change in the normal fibers. The unique starting label identifies this neighborhood with one sheet over the cyclic quotient along the event set.

For continuous maps, isolate that compact event set away from the time ends, degeneracies and origin. Perturb the section and scalar transversely there and the section transversely elsewhere, preserving the zero-free collars. The compact one-manifold of section zeros on the negative side, including its frontier, has even boundary count. The time faces contribute the two protected degrees and the scalar face contributes the event degree just computed. This proves the identity. Compactness also gives the asserted stability. $\square$

## 4. Exact finite-error certificates

The [checker](../code/radial_degree_v407.py) uses closed axis-aligned boxes around the polygon edges, padded by the coordinate error $e$. Oblique edges can be subdivided. It checks simplicity and winding, and takes the squared distance to the nearest box as $r^2$. Every straight interpolation to a registered redraw stays in these boxes. The wall exclusion uses the boxes. The parity computation uses the reference itself.

**Cover all directions.** With $-N\le t\le N$, use four vectors
$$
 (N,t),\quad(N-t,N+t),\quad(-t,N),\quad(-N-t,N-t)
$$
and their simultaneous quarter turns. Let $A,B,C,D$ be their positive multipliers to the contacts. After removing a common positive factor, $H$ becomes $(\sqrt2 F,G)$ where
$$
                F=B-A-D,\qquad G=C-A-2D .
$$
On each closed slope interval enclose the multipliers for each box. If a ray coordinate ranges in $[u,v]$ and a box coordinate in $[l,h]$, a multiplier $m\ge0$ requires $mu\le h$ and $mv\ge l$. Intersect both coordinate constraints and round outwards. Merge overlapping intervals on each ray and take products of the four resulting lists.

Every product must have a strict sign for $F$ or for $G$. Otherwise bisect the slope interval, declining the center if the depth limit is reached. This excludes $H=0$ on the entire tube. Each product isolates its part of the angular solution set over this sector, since distinct intervals on each ray have positive gaps.

**Count on the reference.** Use a direction slightly to the right of the positive $G$ axis, so the test equation is $F=\eta G$ for sufficiently small $\eta>0$ with $G>0$. Products with a strict sign for $F$, or with negative $G$, contribute zero. On every remaining product $G>0$. Its contribution is the parity of the number of angular tuples at the two sector ends with $F>0$, counted with multiplicity. Sum modulo two. A product giving odd parity may contain several crossings.

To justify this rule, first take generic polygon vertices and seams. On each edge the direction is strictly monotone, and no two different rays simultaneously hit a vertex. The four-ray solutions over a sector are then arcs and circles, obtained by joining the two incident edge germs at a vertex, even at a fold. At a regular point the three angle equations eliminate three parameters, so the remaining count is the parity of sign changes of $F-\eta G$. A circle contributes zero and an arc contributes its endpoint sign difference. This remains true at folds by the one-dimensional degree rule, or by smoothing the fold locally.

For ties, choose $\eta$ small enough to count equality $F=0$ as nonpositive at all limiting active seam hits. Move each seam infinitesimally counterclockwise and then perturb the polygon generically by a still smaller amount. Strict signs and the separation of radial groups persist in slightly enlarged intervals by compactness. The limiting hits on a ray $v$ are exactly the positive intersections on edges whose endpoint determinants $\det(v,p)$ straddle zero with the convention $\le0$ versus $>0$. A positive collinear vertex moves to the negative side relative to the rotated ray. A collinear edge contributes no interior hit. Tangencies can contribute two copies. This computes the unchanged degree, including at a seam shared by different charts.

## 5. A square core and four arms

**Corollary 407.3.** Suppose $\Gamma$ encloses $(-r,r)^2$ and lies in
$$
 [-2r,2r]^2\ \cup\ \{|x|\le r\}\ \cup\ \{|y|\le r\}.
$$
Then it inscribes a square of side at least $\sqrt2 r$. For example, a central box $[-2,2]^2$ with four centered arms of width two extending to $\pm100$ passes at $r=1$. The points $(2,2)$ and $(0,100)$ violate the far-direction hypothesis of Theorem 407.1 at this radius.

**Proof.** A boundary event before the end of the radial interpolation would require both coordinates of $H$ on the target to be strictly positive. Choose the more diagonal of the two middle directions, reversing the four rays if necessary to call it the direction of $c$. Its angle $\phi$ to the nearest coordinate axis lies in $[\pi/8,\pi/4]$. Put $z=\tan\phi$, $P=\cos\phi$, $Q=(\cos\phi+\sin\phi)/\sqrt2$. The maximum absolute direction coordinates on the rays of $a,c$ are $P$, and on those of $b,d$ are $Q$. The open core forces $a\ge r/P$ and $d\ge r/Q$. Thus
$$
 cP>r(1+\sqrt2 P/Q)=r\left(1+\frac{2}{1+z}\right)\ge 2r .
$$
The smaller absolute coordinate $zcP$ exceeds $r$, since $z^2+2z\ge1$. This contradicts the stated containment. As before, a final boundary square suffices and otherwise the protected degree is one. $\square$

The checker’s `square_core` function verifies the containment on padded edge boxes and excludes those boxes from the open core. For example, shrink the central half-width to $7/4$ and the arm half-width to $3/4$. Coordinate errors up to $1/4$ then preserve the conclusion with $r=1$ by winding.

## 6. Results and limits

At coordinate error $1/16$ the required squared side on each [v341 fixture](v341-ledge-and-component-certificates.md) is $(i-1/8)^2/2$. First try centers of the old integer-origin squares of side $i$, then other eighth-grid centers meeting the disk clearance. The slope subdivision uses $N=1024$. The ledger covers the four-ray search alone. Blank [ledger](../results/v407/radial-frames.csv) rows are inconclusive.

| Family | Rows | First grid | Extra centers | Total | New over v406 |
|---|---:|---:|---:|---:|---:|
| Single terrain | 282 | 183 | 13 | 196 | 98 |
| Glued terrains | 194 | 99 | 8 | 107 | 92 |

Of the 303 successes, 113 overlap the 116 [v406 certificates](../results/v406/strip-frames.csv). Their union has **306** explicit finite-error guarantees. All 476 references already had separate qualitative component certificates. Eight successful rows have two odd products each. The [tests](../tests/test_radial_degree_v407.py) also compare with direct polygon censuses on three generic examples with respectively one, two and one protected squares. Even protected degree can coexist with actual large squares.

~~~sh
python code/radial_degree_v407.py | diff - results/v407/radial-frames.csv
python tests/test_radial_degree_v407.py -v
~~~

The remaining issue for arbitrary Jordan curves is that the correction $k$ may be odd. A single unsuccessful center gives no obstruction to a square elsewhere. In particular these results leave the universal [inradius conjecture](v343-incircle-and-disk.md) open.
