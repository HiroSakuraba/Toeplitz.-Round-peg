# v399. A fixed square-size cutoff at an oscillating cusp

Benjamin John Schulz research program · working proof for review

A narrow cusp can turn back on itself and defeat a diameter-versus-chord test at every scale. The two arms can even visit the same range of slopes infinitely often. A square on the arms has a stronger requirement. Two parallel sides of that square must sample the arms at nearly the same abscissae. This gives an exclusion test on pairs of secants and a fixed positive cutoff on an explicit sequence of inscribed-square problems. Throughout, an **ordered** square has its four distinct vertices in square order in one traversal of the curve, in either geometric orientation. For degree we orient the curve counterclockwise and use **graceful** in Schwartz’s sense, with the square also traversed counterclockwise. Size estimates below distinguish its side from its diameter (diagonal).

## 1. Which secants can meet across a join?

Suppose two arms are graphs of functions $F>G$ on $0<x\leq 1$, agree at zero, and each has Lipschitz constant at most $L<1$. Traverse one arm inward and the other outward. Three consecutive square vertices cannot lie along one arm. Its two consecutive secants have slope magnitudes less than one, whereas two perpendicular nonvertical lines have slope product minus one. If all four contacts lie on these arms, assign a tip contact to either incident arm consistent with cyclic order. The only allocation left is two on each. Orient each of these two chords by increasing abscissa. They must be the *same vector* $(u,mu)$, with $u>0$ and $|m|\le L$. Write $x,y$ for their left endpoints on the lower and upper graphs respectively. The vector between left endpoints is $\pm(-mu,u)$. Thus with $r=\min(x,y)$ and $g=F-G$,
$$
 |F(y)-G(x)|=u,\qquad |y-x|=|m|u,\qquad
 u\leq g(r)+L|y-x|.
$$
In particular
$$
 u\leq \frac{g(r)}{1-L^2},\qquad
 |y-x|\leq \frac{L g(r)}{1-L^2}. \tag{1}
$$
This includes $r=0$, which forces $u=0$. Define the forward secant slope $D_u F(y)=(F(y+u)-F(y))/u$. If
$$
 D_u F(y)>D_u G(x) \tag{2}
$$
whenever both intervals exist and satisfy (1), the arms contain no ordered square. Reversing the strict inequality also works. Checking all directions independently loses the displacement restriction in (1). These tests involve only the target graphs. To use this local exclusion in an approximation proof one must also control the chosen approximations.

## 2. A family with a common cutoff

Set $k=1/16$. Let $h$ be continuous on $[0,2]$, continuously differentiable on $(0,2]$, with
$$
 |h'|\leq 1/16,\qquad
 |h'(s)-h'(t)|\leq \frac{|s-t|}{2\min(s,t)}\quad(s,t>0).
$$
For $0\leq e\leq 1/8$ define
$$
 H_e(x)=h(x+e)-h(e),\quad w_e(x)=k((x+e)^2-e^2),\quad
 F_e=H_e+w_e,\quad G_e=H_e-w_e .
$$
Use the two graphs over $[0,1]$ and close them by the vertical interval at $x=1$. These are Jordan curves. The target has $e=0$. For $e=2^{-j}$, $j\ge3$, take the polygon $P_e$ obtained by linear interpolation of both graphs on the same uniform grid of step $e^2/64$, retaining the cap. This construction uses just function evaluations. Give each arm a fixed third of the parameter circle, linear in $x$, and the cap the remaining third, linear in height. The resulting polygons converge uniformly with this registration by the Lipschitz bound and $e\to0$.

**Claim.** Every ordered square on the target, each shifted curve, and every $P_e$ touches the cap and both graphs. Every such square has diameter greater than $1/16$, hence side greater than $1/(16\sqrt 2)$.

**Proof of (2).** All slopes have magnitude at most $1/16+2k(1+1/8)<L=1/3$, also after interpolation. On a mesh interval the derivative of either shifted arm varies by at most $(1/(2e)+2k)e^2/64\leq E=k e/4$. Each interpolated slope is the average derivative there, hence differs from the true one by at most $E$ almost everywhere. The ordinate error at $r$ is at most $Er$ since both start at zero. For the exact graphs use zero actual error, bounded by the same $E$, including $e=0$. Set $z=r+e$. The actual gap satisfies $g(r)\leq 2k z^2+2Er\leq (5/2)k z^2$. Equation (1) then gives $|y-x|\leq(15/16)k z^2$.

The upper derivative at $y+t$ minus the lower one at $x+t$ is at least
$$
 4kz-\frac{|y-x|}{2z}-2E
 \ \geq\ (97/32)kz>0
$$
almost everywhere for $0<t<u$. The term $4kz$ comes from the *sum* of width derivatives, while the middle term bounds the change of the centerline derivative between the two shifted abscissae. When $z=0$, (1) already precludes a positive $u$. Average in $t$ to obtain (2). The gap of the polygons is strictly positive away from the tip because it is the linear interpolation of $2w_e$.

**Closure and size.** A square supported on just one graph and the cap would have either three contacts on one piece or two parallel sides, one vertical and one on the graph. Both possibilities are excluded. The same argument for three collinear cap points is immediate. For a square of diameter at most $d=1/16$ touching all three pieces, both graph contacts have $x\geq1-d$. At a common abscissa there the gap is at least $2k(1-d)^2$, including on $P_e$ because the width is convex and the grids coincide. Moving one abscissa by at most $d$ loses at most $Ld$ vertically. But $2k(1-d)^2-(1+L)d=163/6144>0$, so the contacts are farther apart than its diameter. This proves the claim, including contacts at joins.

**Independent cap square.** On the target the equation $1-x=2kx^2$ has the single root $x=2\sqrt6-4$ in $(0,1)$. The heights $F_0(x),G_0(x)$ lie strictly inside the cap's height range because $|h(1)-h(x)|\leq k(1-x)<k(1-x^2)$. They give an axis-aligned square of side $5-2\sqrt6$. This supplies an independent check on existence. The cutoff constrains every ordered square and can be used to transport parity.

## 3. Odd parity on the large side of the cutoff

Schwartz's Corollary 3.5 gives an odd number of unlabelled graceful squares on a generic simple polygon. Use a generic perturbation of each *fixed* $P_e$, with the same cyclic vertex list, keeping the vertex displacement arbitrarily small. Collinear subdivision vertices may first be suppressed without changing the image. These polygons can be chosen simple. They can also be chosen with every graceful square still of diameter $>d$. Here are the two compactness details.

* A hypothetical sequence of bad squares on polygons tending vertexwise to this fixed $P_e$ has a convergent subsequence of four parameters. Positive limiting diameter gives a forbidden square on $P_e$ of diameter at most $d$.
* Zero limiting diameter puts all four parameters at a single point by injectivity. Eventually they lie on at most two incident straight edges in that fixed combinatorial type. Three on one edge are collinear. Two on each require parallel opposite sides on the two incident lines, which intersect at their vertex (coincident lines cannot support a square either). This argument is only applied with the number of vertices fixed.

Choose perturbations within $e$ and within these open neighborhoods. The actual $P_e$ themselves are explicit and require no genericity for the cutoff. The perturbations compute their mod-two degree. The positive limit of a sequence of squares above the cutoff also gives an ordered square on the target by compactness.

More precisely, the **graceful, cyclically unlabelled square section on the target has mod-two degree one above diameter $d$**. For clarity, use the open manifold of cyclically ordered four distinct parameters modulo cyclic relabelling. Take the linear four-dimensional subspace of $(\mathbb R^2)^4$ of labelled square tuples $(A,A+v,A+v+Jv,A+Jv)$, allowing $v=0$, where $J$ rotates by a quarter turn. Project the four evaluations to its orthogonal complement. This descends as a rank-four bundle section since cyclic permutation preserves the subspace and the Euclidean metric. The counterclockwise square orientation matches Corollary 3.5. Each nondegenerate graceful square is counted once. Restrict to tuples for which the *target* image diameter exceeds $d$. In the closure of the ordered parameter simplex, at a collision face any square zero is entirely collapsed. The diameter wall has no square by Section 2. Thus on the boundary of this region the target residual has a positive minimum by compactness. Equivalently the zero set is compactly contained in the open manifold, where the ordinary mod-two local degree is defined.

Uniform convergence and straight-line homotopy of evaluation sections now identify this degree with the generic counts. For large indices every graceful zero of the perturbations lies in the fixed region: otherwise take a converging sequence of offending tuples. Their approximant diameters exceed $d$, their target diameters are at most $d$, and uniform convergence gives a target square of diameter exactly $d$. Generic transverse polygon squares contribute one each modulo two; on an open edge chart the square equations are linear, so an isolated interior solution is regular. One may take polygons with no vertex contacts by genericity. The same fixed-boundary argument applies to each $P_e$ with its own section and its own fixed diameter region. Odd degree also persists under sufficiently small registered perturbations of the target. A perturbation of uniform error $b$ has a square in the target region of diameter greater than $d-2b$.

[Richard Evan Schwartz, *A Trichotomy for Rectangles Inscribed in Jordan Loops*, Corollary 3.5](https://www.math.brown.edu/reschwar/Papers/sweepout.pdf)

## 4. A rough tip and a failure control

For an explicit $h$, on each positive dyadic interval $[b,2b]$ prescribe $h'$ by linear interpolation of $0,1/16,0,-1/16,0$ at the five equally spaced knots. Integrate with $h(b)=0$. Zero integral over each period makes the pieces agree and $h(0)=0$ makes the result continuous. On the smooth pieces $|h''|=1/(4b)\leq 1/(2x)$. Integration gives the derivative hypothesis in Section 2. All mesh evaluations at rational abscissae are rational.

Neither arm has a limiting tangent at the tip. On arbitrarily small intervals both arms attain slopes on both sides of zero since the width derivative tends to zero. A monotone linear projection through the join would have to be monotone in opposite senses on the two outward arms. Its derivative $p+q s$ would have to have opposite weak signs on the two slope ranges, which overlap on an interval. This forces $p=q=0$. The diameter/chord ratio for the subarc joining equal abscissae $x$ through the tip is at least $x/(2kx^2)$, which tends to infinity. This example therefore tests two genuine weaknesses of simpler join criteria.

**Control with actual collapse.** Keep a horizontal centerline. On each $[b/2,b]$, $b=2^{-j}$, $j\geq0$, take half-width $b^2/16$ on $[3b/4,b]$. Interpolate linearly to the preceding plateau height $b^2/64$ at $b/2$. These arms are Lipschitz with constant at most $3/16$, and the half-width is comparable to $x^2$. Every plateau contains a continuum of ordered axis-aligned squares of side $b^2/8$, by translating a left edge in the plateau while leaving room for the right edge. Thus quadratic narrowing and small Lipschitz constant alone allow actual collapse. Their parity can be determined by a deformation.

### Zero degree for the collapsing plateau families

In this control the two graphs have opposite weak slope signs. If a square uses two sides on the graphs, equality of their slopes forces both to be horizontal. Equation (1) before taking inequalities then gives $y=x$. The full interval $[x,x+u]$ must lie on a common plateau, where $u=2w(x)=b^2/8$. Conversely every such interval gives a square. This describes the entire two-arm square set. The distinct possible diameters are $\sqrt{2}b^2/8$, none equal to $d=1/16$.

For $0<t\leq1/16$ replace the half-width $w(x)$ by $w(x)+t x^2$. Its secant slopes are strictly positive for every nontrivial interval. Both arm Lipschitz constants stay below $1/3$, since $3/16+2t\leq5/16$. No ordered square can lie on the two arms. Any ordered square using the cap and only one graph is excluded as in Section 2. For a square of diameter at most $d$ that uses all three pieces, both graph contacts would lie in the outer plateau $x\geq 1-d>3/4$, where their vertical separation is at least $1/8$. This is impossible for every $t$, including zero. Thus the whole deformation avoids the physical wall at $d$.

Fix a plateau with $b\leq1/2$. Its entire closed interval of translated squares is isolated in the ordered configuration space modulo cyclic relabelling. For example, restrict all graph abscissae to $(b/2,5b/4)$ on their two arms and restrict the diameter between the midpoints to the neighboring plateau diameters. The entire interval of roots is strictly interior, and the classification gives no boundary root. Its **local mod-two degree is zero**: the boundary stays free of roots for sufficiently small positive $t$ by compactness, and then its interior has no roots either. Equivalently any band bounded away from zero, below $d$, whose two walls miss the listed diameters has degree zero by the same argument. No sum of infinitely many local indices at the collapsed configuration is needed.

The degree above $d$ on the unperturbed plateau curve is **one**. To see this, first fix small $t>0$ and take polygonal interpolants of the tilted width on uniform dyadic grids containing $3/4$. All interpolated width secants are strictly positive, the slope bound is preserved and the outer plateau region retains half-width at least $1/16$. Thus every ordered square on each of these polygons has diameter greater than $d$. Apply the fixed-polygon perturbation and fixed-wall compactness argument in Section 3 to get odd degree on the tilted curve. To transfer it back, choose $t$ arbitrarily small. The original curve has no root on its diameter wall or on a positive-diameter collision face, so its degree region has a uniform boundary margin. All tilted roots lie inside this fixed region for sufficiently small $t$; otherwise a subsequence would limit to an original root of diameter $d$. Hence the upper degree survives even on the curve with infinitely many collapsing square families.

## 5. What transfers to a mixed Jordan curve?

Sections 1 and 2 exclude any small ordered square whose contacts are confined to such a two-arm neighborhood, regardless of how the rest of the curve closes. On a different closure the numerical cap bound requires replacement. A useful gluing statement is the following. Suppose registered generic polygons converge to an embedded target. Cover its parameter circle by finitely many open intervals. In each interval, all sufficiently late polygons exclude ordered squares wholly in that interval. Choose $0<\delta\le1/4$ so every parameter arc of length at most $\delta$ lies in a cover member (use a Lebesgue number). The largest parameter gap $g$ of a square is at least $1/4$. The complementary arc contains all four corners, so $1-g>\delta$. The endpoints of that gap are adjacent corners at circle distance at least $\delta$. For target inverse separation
$$
 m_\gamma(\delta)=\min_{d_{S^1}(s,t)\ge\delta}|\gamma(s)-\gamma(t)|>0
$$
the polygon side is at least $m_\gamma(\delta)-2\|P-\gamma\|_\infty$. With a partial cover, injectivity localizes any collapsing subsequence to a common parameter outside the covered neighborhoods, after passing to a further subsequence. This gluing statement is conditional on constructing one approximation sequence working on all patches. The explicit graph interpolation proves that compatibility for the capped family above.

The recent C² formalization motivates checking the collapsed boundary directly. Both capped examples have finite length. The Asano–Ike rectifiable-curve preprint already covers square existence here. Greene and Lobb also give existence results for two-graph loops. The conclusion established here concerns the entire graceful parity above a specified cutoff on a three-piece loop. The plateau computation handles an infinite list of collapsing families through a single tilt. When slopes of both arms oscillate and (2) fails, a tilt that removes every local family may be impossible. A next test is to certify even degree in one isolated band with overlapping slopes and no simultaneous straightening deformation yet known. Arbitrary Jordan curves need not have two graph arms near a collapse point.

[Asano and Ike, *The rectifiable rectangular peg problem*](https://arxiv.org/abs/2412.21057) · [Greene and Lobb, *Square pegs between two graphs*](https://doi.org/10.4171/CMH/619) · [Yoo, pinned C² Lean source](https://github.com/yooeonwoo/inscribed-square-c2-lean/tree/7f831ce45b8fcd967e25fdddf105130a89f63ad5)

Run `python tests/test_cusp_v399.py -v` for the exact rational controls and `python code/cusp_v399.py` for the certificate constants. The all-scale assertions above follow from inequalities, independently of the finite replay.
