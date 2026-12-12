# v412–v413. Mergers and collapse under registration

12 December 2026

Here $e$ bounds coordinate error at corresponding parameters of two continuous loops. Write $\|\cdot\|_\infty$ for the coordinate norm and $|\cdot|$ for Euclidean length. Only the final curve and the reference polygon need be Jordan. A square is inscribed when its four vertices lie on the curve.

## 1. Which excursions can merge?

For two distinct fixed parameters $b,c$ on a Jordan parametrization $\gamma$, take the two closed parameter arcs joining them. Define
$$
 M_O(b,c)=\max_{I}\min_{u\in I}|\gamma(u)-O|.
$$
At radius $h$ they belong to the same open excursion precisely when $M_O(b,c)>h$. Indeed a connected open subset of a circle containing both parameters contains one of these arcs. Maxima and minima preserve uniform bounds, so moving $O$ by distance $d$ and redrawing with error $e$ changes $M$ by at most $d+\sqrt2 e$. This controls mergers even when the curve crosses a circle infinitely often.

**Parity across a merger.** Fix an angle interval as in [v409](v409-v410-moving-centers.md) and a connected compact set of centers. Choose $h$ so that both far contacts must stay strictly above $h$ throughout. At a reference center use the excursions above $h-d-\sqrt2 e$ as fixed parameter labels, where $d$ bounds center motion. Every actual excursion at $h$ lies in one such parent. For any fixed redraw satisfying deficit, the sum of degrees of the ordered child pairs inside each ordered parent pair is constant as the center and angle move. Indeed the parent labels are clopen on the compact solution space. At a given fiber only finitely many open child labels meet that compact fiber, so excision gives the sum. This proves a necessary balance law even when several mergers occur at once.

For example, if one has two groups of candidates at the ends of a center path and every cross-match has $M_O\le h-d-\sqrt2 e$ in at least one coordinate, no parent pair can carry odd degree at both ends. The deficit is impossible. Here candidates may be whole parameter intervals provided the inequality holds for every pair of points compared. Fixed low separators as in v409 often give a sharper bound.

## 2. Square configurations on a lattice polygon

There is a separate merger question for actual squares. Let the simple rectilinear reference polygon have vertices in $g\mathbb Z^2$, $g>0$. Parametrize each edge affinely. Form a compact space $X_e$ of four source parameters together with a placement whose corners are within $e$ in coordinate norm of the corresponding reference points. Include collapsed placements. The four corners in cyclic order are
$$
 (x,y),\quad (x+p,y+q),\quad (x+p-q,y+p+q),\quad (x-q,y+p).
$$

**Incidence lemma.** For $0\le e<g/8$ the inclusion $X_0\subset X_e$ induces a bijection on components, also modulo cyclic relabeling. For a component of $X_0$ of minimum side $m$, every placement in its enlarged component has side at least
$$
                         m-2\sqrt5\,e.
$$

**Proof.** Fix one closed reference edge per parameter. Each such chart is convex in its interval coordinates and placement variables. In any finite intersection each parameter is either free on one edge, fixed at a common endpoint, or impossible. Use a cyclic subdivision of the parameter circle, so this includes the starting vertex. Each possible contact is therefore constrained to an axis rectangle obtained by padding an edge or a point by $e$.

For a given $(p,q)$ we need a common $x$ in four closed intervals and independently a common $y$ in four others. Compare every lower endpoint with every upper endpoint. Differences among the offsets $0,p,p-q,-q$ and $0,q,p+q,p$ give rows
$$
 n\cdot(p,q)\le b_n+2e,\qquad b_n\in g\mathbb Z,\qquad n\in\{-1,0,1\}^2.
$$
Rows may repeat. If the original system is infeasible, the Farkas alternative gives a nonnegative dependence of normals with negative weighted right side. Normalize weights to sum one and minimize that right side at an extreme point. At most three rows occur. A zero row needs weight one, an opposite pair needs weights $(1,1)$, and a minimal triple has primitive weights given by the absolute pairwise determinants divided by their gcd. These triples have weights $(1,1,1)$ or $(1,1,2)$ up to permutation. Indeed at most one pair can be independent diagonals. The integral weighted right side is at most $-g$, and padding adds at most $8e$. Thus every empty intersection stays empty. All other intersections persist by inclusion. The intersection graph of this finite compact connected cover gives exactly the components. Cyclic relabeling acts on the same graph throughout.

For the length estimate take any nonempty chart. Increase the common right-side allowance $\delta$ from zero to $2e$. The feasible side-vector polygon is bounded. Its support in each unit direction is continuous by compactness from above and interpolation with a feasible point at zero from below. It is piecewise affine since every maximizing face contains a vertex and there are finitely many independent row pairs. Along a vertex piece the derivative $w$ satisfies $n_1\cdot w=n_2\cdot w=1$. For two axes, two diagonals or one of each, direct solution gives $|w|^2\le5$. Hence support increases by at most $2\sqrt5 e$. By separation every enlarged side vector is within that distance of an original vector in the same chart. This proves the estimate, including for segments and singleton polygons at zero.

**Consequence.** A positive component of odd mod-two local square degree, counted modulo cyclic shifts, forces a square of side at least $m-2\sqrt5 e$ for every registered redraw with $e\le g/8$. For strict inequality apply degree continuation to the straight homotopy. Its actual square configurations lie in $X_e$. Every collapsed placement in $X_e$ belongs to the enlarged collapse component. The gap argument below separates positive reference placements from collapse and forbids a connected set meeting both ranges. Thus the chosen component isolates a compact part of the actual zero set away from repeated parameters. Excision preserves its aggregate degree even if the actual solutions split. At equality approximate the final time from below and use compactness. The original minimum is at least $g/\sqrt2$ by Section 3, so the lower bound stays positive. The incidence statement itself uses a strict inequality.

## 3. A size gap for arbitrary rectilinear polygons

Remove redundant straight vertices. Let $\Delta$ be the minimum sup distance between nonincident closed edges of any simple rectilinear polygon. It is positive, and $\Delta\ge g$ on the preceding lattice. For the span $D=|p|+|q|$ of a square, both coordinate ranges equal $D$.

**Gap lemma.** Every placement in $X_e$ satisfies
$$
                 D\le4e\qquad\text{or}\qquad D\ge\Delta-2e.
$$

Indeed if $D<\Delta-2e$, the four registered reference points have sup diameter less than $\Delta$. Their edges must be pairwise incident or equal. A polygon cycle with at least four edges admits at most two such distinct edges. Thus the contacts lie within $e$ of a straight line or of two incident perpendicular rays. A straight line gives $D\le2e$. After a coordinate reflection and translation the two rays are the positive axes. Every actual contact has both coordinates at least $-e$ and at least one at most $e$.

Write the bottom, right, top and left vertices as
$$
 (a+v,b),\quad(a+D,b+v),\quad(a+u,b+D),\quad(a,b+u),
 \qquad u,v\ge0,\quad u+v=D.
$$
If $D>2e$, the right vertex has first coordinate above $e$ and the top vertex has second coordinate above $e$. Hence $b+v\le e$ and $a+u\le e$, giving $D\le4e$. This local estimate is attained by the diamond centered at $(e,e)$ with axis radii $2e$ near the two rays.

**Theorem.** For $e\le\Delta/6$, every registered Jordan redraw inscribes a square with
$$
                  \text{side}\ \ge\ (\Delta-2e)/\sqrt2.
$$

For strict inequality choose any span cutoff between $4e$ and $\Delta-2e$. The gap lemma excludes this cutoff throughout straight interpolation. On the space of distinct parameter quadruples modulo cyclic shifts use the rank-four section of [v407, Section 2](v407-four-ray-degree.md), obtained by quotienting four planar evaluations by the linear space of square placements. Use the sum of absolute coordinate differences of the first side on zeros, or equivalently the horizontal range of all four evaluations, which is cyclically invariant everywhere. Zeros above the cutoff have a compact collar away from repeated parameters. The mod-two degree there is invariant.

To compute the reference degree, round corners on a continuously shrinking scale, leaving straight portions unchanged. In a fixed small neighborhood of each corner use a smooth rounding monotone in both incident coordinate directions, for example by smoothing the absolute-value graph in bisector coordinates by an even compactly supported mollifier. Such a patch is a 1-Lipschitz graph in those coordinates, including its straight continuations. It contains no square since the two sides and two diagonal directions modulo $\pi$ are spaced by $45^\circ$ and cannot all lie in the allowed $90^\circ$ interval. Edge interiors also have graph neighborhoods. Compactness therefore excludes a sequence of shrinking squares as the rounding tends to zero. A limit would place all four parameters at one reference point by injectivity. The gap at the polygon then ensures that sufficiently small roundings have all squares above the cutoff throughout the deformation.

By smooth planar Schoenflies and ambient isotopy of smooth embedded circles, the rounded loop deforms through smooth embeddings to a noncircular ellipse, matching orientation. A compact smooth isotopy uniformly excludes shrinking squares by the same local graph argument in tangent coordinates. Use a smaller positive cutoff along this isotopy, counting all squares. The ellipse has one regular geometric square by [v407](v407-four-ray-degree.md). Thus the original degree above the gap is odd. At the target some square has span at least $\Delta-2e$, and its side is at least its span divided by $\sqrt2$. At $e=\Delta/6$ take intermediate times increasing to one. The degree argument allowed nonembedded intermediate loops, and compactness retains the positive bound.

The [spacing calculator](../code/spacing_v413.py) returns the exact squared side floor for rational rectilinear inputs. It removes straight subdivisions before testing nonincident edges.

## 4. Dropping the registration requirement

**Tube theorem.** Let $\Gamma$ be any Jordan curve in the closed coordinate $e$-neighborhood of the reference boundary $L$. Suppose it encloses one point inside $L$ at sup distance strictly greater than $e$ from $L$. Then the side bound of Section 3 still holds for $e\le\Delta/6$. The odd-component bound of Section 2 also holds in its stated range. Folds, backtracking and arbitrarily many visits to the same part of the tube are allowed.

**Constructing a comparison map.** Orient both curves positively. For $E$ sufficiently close to $e$ with $e<E<\Delta/2$ and a parametrization $\gamma$ of $\Gamma$, there is a continuous degree-one circle map $h$ with
$$
                 \|\gamma(t)-L(h(t))\|_\infty<E.
$$
Here $L$ also denotes a parametrization. Here $E$ can always be taken below the indicated interior point's clearance. At a fine partition of the source circle choose points of $L$ within $e$ of the images of the nodes. On each subinterval join the two choices on $L$ inside the closed box of radius $(E+e)/2$ about the first image. The second choice lies there by uniform continuity with oscillation strictly below $(E-e)/2$. The intersection of this box with $L$ is connected. It meets at most two incident edges, and if it meets both it contains their common corner by coordinate convexity. This constructs the map. Its degree is one by winding about the specified interior point during straight interpolation. One can approximate $h$ by a generic piecewise linear circle map while retaining the strict bound.

Deform the identity to $h$ by interpolating lifts. Throughout this deformation of $L$, all actual placements lie on the same reference polygon. Then interpolate $L\circ h$ to $\gamma$. At interpolation time $t$ each placement has reference parameters given by applying $h$ to the four source parameters, and error at most $tE$. The gap lemma applies verbatim. For the component version use the same reference-parameter map to label zeros in $X_{tE}$, with the varying lift map during the first stage. The isolated parts still have invariant local degree. Repeated *source* parameters are impossible at positive zeros, regardless of the behavior of $h$. To include the closed thresholds, take $E\downarrow e$ and times $t\uparrow1$ with $tE$ strictly below the threshold. The intermediate loops approach $\gamma$ uniformly since the error is at most $(1-t)E$.

**A family with backtracking.** Take the $6$ by $4$ rectangle with the notch $(3,13/4)\times(1,4]$ removed from the top, using the boundary of the resulting region. The closest nonincident edges are the walls of the notch, so $\Delta=1/4$. Every Jordan loop in the closed coordinate tube of radius $1/24$ about this boundary enclosing $(1,1)$ inscribes a square of side at least $1/(6\sqrt2)$. The loop may run repeatedly along the two sides of a long thin fold inside the tube. The bound depends on the width of the notch even when the long edges are redrawn with infinite length.

## 5. Pulling back the v411 certificates

The same tube hypothesis suffices for **all 476** [v411 certificates](v411-pair-cuts.md) at $e=1/16$. Here $\Delta\ge1$ and one can use the center of an interior unit cell as the enclosed point. More generally any interior point of clearance greater than $e$ works. This is an extra topological hypothesis on the redraw. A tiny loop entirely near one edge need not enclose such a point.

**Proof.** Take any $s'<s$ sufficiently close to the certified floor. Choose $E>e$ sufficiently close to $e$ and $h$ as above, piecewise linear with no flat intervals and no extrema at grid nodes. On the target pair torus put $H=h\times h$. All pulled-back long tiles have chord length at least $s'$ by continuity of the finitely many box gaps. All strict safety tests persist with $E$ in place of $e$. For a cut certificate the specified cut center has clearance at least $s'/\sqrt2$ in the enlarged boxes and remains interior by winding. The strict avoidance of opposite directions on the original short tiles persists on their enlarged boxes by compactness.

Pull back the marked chain by taking the union of its inverse-image cells, subdividing at the breaks of $h$. Its boundary is the inverse image of the original boundary modulo two. Indeed grid lines have transverse preimages, and interior subdivisions cancel. Each reference edge is covered with odd multiplicity at a generic point since $H$ has degree one modulo two. Equivalently each one-dimensional coordinate has an odd number of preimages at a regular value. On every pulled-back safe cycle the target residual is homotopic through nonzero vectors to $G_{\rm ref}\circ H$ by the same safe-sign argument. Its winding therefore equals the original winding modulo two. This already proves the local case.

For the cut case assume deficit at $s'$. In the two-point degree keep the target residual fixed while changing the angular ratio from that of $\gamma$ to that of $L\circ h$ by straight interpolation of the evaluations about the cut center. On pulled-back short tiles the ratio never reaches $-1$, and on pulled-back long tiles the residual never vanishes. Hence the degree over $(-1,\xi)$ stays odd. Perturb the reference angular difference as in v411 and pull back its half-integer cycle. Choose generic levels avoiding vertices of the subdivision at folds, so each arc has ordinary local multiplicity one. The same degree gives odd winding on this cycle.

Now pull back the v411 chain between the reference angular cycle and corrected boundary, including both seams. It remains supported on pulled-back long tiles. The boundary rule follows by subdividing at folds as above, choosing the angular cycle transverse to the images of the fold lines. The target residual therefore gives identical winding parities on the two pulled-back cycles. The corrected boundary has even parity by safety, a contradiction. Let $s'\uparrow s$ and use compactness.

## 6. What survives refinement?

For a sequence of lattice polygons registered to a fixed Jordan curve with $e_n\le g_n/8$ and $e_n\to0$, any odd positive components with minimum sides $m_n$ force a target square of side at least $\limsup m_n$ if that limit superior is positive. This follows immediately from Section 2 and compactness. Even a single approximation meeting the spacing condition of Section 3 suffices for existence.

A general Jordan curve has no known approximation guarantee of this strength. When the spacing becomes much smaller than the registration error, the gap may close and the incidence proof no longer applies. Uniform convergence alone gives no positive limiting side. The open step is to control large components through those mergers, or to exclude the corresponding odd angular witnesses by another argument.
