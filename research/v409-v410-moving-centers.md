# v409–v410. Moving centers and nested excursions

**Working proofs** · 12 December 2026

The aim is to constrain a hypothetical counterexample by following *where* the four-ray obstruction occurs. These are proposed deductions using [v407, Theorem 407.2](v407-four-ray-degree.md). The arguments need independent review. The general problem stays open.

## 1. A moving angle with odd degree

Fix a Jordan curve $\Gamma$, an interior origin $O=0$ and $0<r\le\operatorname{dist}(0,\Gamma)$. Work under the **deficit assumption** that no inscribed square has side at least $\sqrt2 r$. Write $J$ for the positive quarter turn and $\hat X=X/|X|$.

Take $A,D\in\Gamma$ and measure the counterclockwise angle $\alpha$ from $A$ to $D$ at zero. Complete the side so that the order $A,P,Q,D$ is counterclockwise.
$$
              P=A-J(D-A),\qquad Q=D-J(D-A).
$$
Here and below, only vertices of a square have to lie on the curve.

**Moving-angle lemma.** For every $90^\circ\le\alpha\le225^\circ$ the following problem has odd mod-two degree. Find $A,D,B,C\in\Gamma$ with the specified angle and a common $t>0$ such that
$$
              B=P+t\hat P,\qquad C=Q+t\hat Q.                   \tag{1}
$$
Thus two contacts are obtained by moving both completed points radially outward by *equal distances*. The four contacts in (1) do not themselves constitute the desired square.

**Proof.** Put $a=|A|$, $d=|D|$. Throughout the angle interval,
$$
 |D-A|^2=a^2+d^2-2ad\cos\alpha\ge 2r^2.
$$
Consequently $t=0$ is impossible. Both completed points stay nonzero by the formulas on Section 2. The upper time face $t=T>\max_\Gamma |X|$ is empty.

At $135^\circ$, after rotating $A$ to the positive horizontal ray, $P,Q$ have directions $45^\circ,90^\circ$ and radii $\sqrt2 a+d,a+\sqrt2 d$. Equation (1) is precisely the positive diagonal direction for the residual $H$ in v407. Its degree is odd since the protected degree is zero. Passing from $H/|H|$ to (1) introduces one uniquely determined positive radial parameter, of local multiplicity one.

For precision, on the parameter four-torus times $(0,T)$ take the map
$$
  (\hat D/\hat A,\ B-P-t\hat P,\ C-Q-t\hat Q)\ \in S^1\times\mathbb R^4
$$
using complex division. Work on the open set where $P,Q\ne0$. Move the target $(e^{i\alpha},0,0)$. At the starting angle, first fixing $\hat D/\hat A$ and then the other two directions is an invertible change of the three angular equations. Polar coordinates give the same local normal equations at the hits. Compactness and degree invariance give the result without assuming transverse rays. For an empty fiber the degree would be zero.

## 2. The same pair of excursions must work at every scale

For $0<\tau\le45^\circ$ set
$$
 L_\tau=\sqrt{3+2\sqrt2\cos\tau},\qquad h_\tau=\frac{r\sin\tau}{2L_\tau}.
$$
An excursion at level $L$ is a connected component of $\Gamma\cap\{|X|>Lr\}$. Let $R$ rotate by $45^\circ$ counterclockwise. For any two far points define the signed length
$$
       F(B,C)=\frac{\det(RB,C)}{|B|+|C|}.
$$
It measures the departure from the $45^\circ$ alignment, with a sign and a physical length scale.

**Nested excursion lemma.** Under the deficit assumption there is one witness $(B_*,C_*)$ from (1) at $135^\circ$, both beyond $(1+\sqrt2)r$. For *every* $\tau$ above, take the excursions $U_\tau,V_\tau$ at level $L_\tau$ containing $B_*,C_*$ respectively. They can coincide. Then
$$
       \inf_{U_\tau\times V_\tau} F<-h_\tau,\qquad
       \sup_{U_\tau\times V_\tau} F> h_\tau.                    \tag{2}
$$

**Geometry.** Write $x=\alpha-135^\circ$. Expanding the completion gives
$$
\begin{aligned}
 |P|^2&=2a^2+d^2+2\sqrt2 ad\cos x,\\
 |Q|^2&=a^2+2d^2+2\sqrt2 ad\cos x,\\
 \det(RP,Q)&=ad\sin x.
\end{aligned}
$$
For $|x|\le\tau$, both norms are at least $L_\tau r$, so $B,C$ stay strictly beyond that level. At $x=\pm\tau$ both norms are at most $L_\tau ad/r$, by dividing their squares by $a^2d^2$. Increasing both radial lengths strictly increases the absolute normalized determinant when it is nonzero. Thus $F(B,C)$ has the endpoint sign and magnitude
$$
         |F(B,C)|>\frac{ad\sin\tau}{|P|+|Q|}\ge h_\tau.
$$

**Why the labels persist.** For fixed $\tau$, restrict the degree to the ordered excursion pair containing $B,C$. These labels are open and closed on the compact solution set for $|x|\le\tau$. A label of odd degree at the middle has a solution at each end, proving (2) for that pair.

At the middle the witness set is compact and lies strictly beyond $(1+\sqrt2)r$ in both coordinates. Only finitely many ordered labels at that level meet it, by a finite subcover by components open in the curve. As $\tau$ increases, the induced partitions of this finite list only coarsen. Each parent degree is the sum of its child degrees modulo two by excision. Starting with odd total degree, choose an odd child at every successive refinement. There are finitely many distinct partitions. A middle witness in the last chosen class works for all $\tau$ simultaneously.

## 3. Two concrete families

**A separate strip for each excursion.** If each excursion beyond $\sqrt5 r$ fits in a strip through the origin of **half-width at most $r/(2\sqrt{10})$**, the curve inscribes a square of side at least $\sqrt2 r$. The strip axes may be chosen independently. There is no common bound on arm lengths or on their number.

Indeed take $\tau=45^\circ$, so $L_\tau=\sqrt5$ and $h_\tau=r/(2\sqrt{10})$. Let $B',C'$ be the orthogonal projections onto the chosen axes for the two excursions. On either excursion the scalar projection has constant nonzero sign by connectedness and distance from the origin. Hence $\det(RB',C')$ has fixed weak sign. But
$$
 |\det(RB,C)-\det(RB',C')|
 \le |B-B'|\,|C|+|B'|\,|C-C'|
 \le h_\tau(|B|+|C|).
$$
So $F$ cannot take values strictly beyond both thresholds in (2). The same proof works with $L_\tau,h_\tau$ for any one admissible $\tau$. At least one excursion in any surviving pair must fail its strip test.

**Example.** Attach two disjoint, arbitrarily long, narrow radial fingers to a unit disk along directions $0^\circ$ and $45^\circ$. Use half-width $1/10$ and place the end tips on those rays beyond radius three. The directions violate the simple far-angle hypothesis of v407 at $r=1$. The excursion test still gives side $\sqrt2$. One can fold the outer parts inside their strips as long as the boundary stays Jordan and the open disk remains inside.

**One wide cone.** Suppose all boundary points beyond $\sqrt3 r$ lie in one cone with apex zero and full aperture $60^\circ$. Again the side floor is $\sqrt2 r$. The cone axis and the heights of the points are arbitrary.

Use (1) at $225^\circ$. With $A$ horizontal, the completed points are
$$
     P=(a-d/\sqrt2,\ a+d/\sqrt2),\qquad Q=(-\sqrt2 d,\ a).
$$
Both radii are at least $\sqrt3r$, so both directions are in the cone. The angle from $A$ to $Q$ and the angle from $P$ to $D$ are each between $90^\circ$ and $180^\circ$. Thus neither $A$ nor $D$ can be beyond $\sqrt3r$. In particular $1/\sqrt3\le a/d\le\sqrt3$.

Writing $\beta$ for the angle between $P$ and $Q$, direct dot and determinant calculations give
$$
 \beta=45^\circ+\arctan\frac{ad}{\sqrt2(a^2+d^2)}
       \ge45^\circ+\arctan\frac{\sqrt3}{4\sqrt2}>62^\circ .
$$
This contradicts the cone aperture. The $60^\circ$ choice is conservative.

## 4. Varying the center

**Continuation lemma.** Let $K$ be a compact connected set of interior centers with clearance at least $r$, and $I$ a closed subinterval of $[90^\circ,225^\circ]$, possibly a point. Use vectors relative to each center in (1). Under the deficit assumption, **one connected component** of the solution set projects onto $K\times I$.

Take a common upper bound $T$ and include both time faces when forming the compact solution set. Each relatively open and closed part has locally constant fiber degree. At a base point isolate the two compact fiber pieces in disjoint open neighborhoods in the parameter and time variables. By compactness the separation persists locally in the base. The same local degree works throughout this neighborhood by homotopy invariance, moving the center and angle in a small ambient ball with zero-free boundary of the isolating region. This argument includes empty pieces. Connectedness makes each degree constant.

If every component missed some fiber, each would have a clopen neighborhood missing that entire fiber. Here we use the compact Hausdorff component theorem that a component is the intersection of its clopen neighborhoods, then compactness of the missed fiber. Take a finite subcover and refine to a disjoint clopen partition. Every part has degree zero, contradicting odd total degree. This gives a continuum of witnesses without requiring a continuous choice.

**What the checker retains.** For $u=\det(B,C)-B\cdot C$ and $v=\det(B,C)+B\cdot C$, the completion gives
$$
 (u,v)=\lambda\big(\sqrt2 ad\sin x,\ 2(a^2+d^2)+3\sqrt2 ad\cos x\big),
 \qquad \lambda=(1+t/|P|)(1+t/|Q|)>1.
$$
Thus $v>0$. The squared radii of $B,C$ differ by a factor strictly below two in either direction, by Section 2 and the common addition of $t$. At the four sample angles the extra necessary conditions are
$$
\begin{array}{c|c|l}
 \alpha & \min(|B|,|C|)/r\ \text{exceeds} & \text{conditions}\\ \hline
 90^\circ&\sqrt5& -u>r^2,\quad -7u\le v\\
 135^\circ&1+\sqrt2&u=0\\
 180^\circ&\sqrt5& u>r^2,\quad 7u\le v\\
 225^\circ&\sqrt3& u>\sqrt2 r^2,\quad 2\sqrt2 u\le v
\end{array}
$$

[The checker](../code/moving_centers_v409.py) subdivides each reference edge into equal pieces. Registration means that corresponding points of two parametrizations differ by at most $e$ in each coordinate. Pad each subedge box by $e$. Check winding at the center and clearance from all boxes. Each bilinear inequality is tested separately by extrema at box corners. Thus retained pairs give an outer bound. Group consecutive potentially high subedges cyclically. A low piece separates runs since a witness is strictly high, even at shared endpoints.

**A change of arms.** For the polygon in `switching_arms`, let the center be $(z,0)$ with $|z|\le1/5$. Take $r=3/4$, $e=1/100$ and 32 pieces per edge. The enlarged midpoint boxes with padding $e+1/5$ guarantee clearance throughout. Mark a piece if it can be high at either end at $135^\circ$. Convexity of distance in the center makes each unmarked piece low on the entire segment.

At the left endpoint only the ordered run pair $(0,1)$ survives. At the right only $(2,3)$ survives. The continuation lemma at the single angle rules out the deficit for every registered Jordan redraw. Yet each individual center on the reference admits an actual solution of (1). For $z\le0$ use absolute coordinates
$$
 A=(z+1,-1),\quad D=(z,1),\quad B=(z+3+2\sqrt2,0),\quad C=(z+4,4)
$$
and $t=2\sqrt2$. For $z\ge0$ turn the construction for $-z$ by a half-turn. Both arms are long enough. Pointwise existence alone misses the obstruction.

## 5. Testing parent and child excursions

On `split_arms` use center zero, $r=99/100$, $e=1/100$ and 16 pieces. At level $\sqrt5$ the surviving run pairs are $(0,1)$ at both $90^\circ$ and $135^\circ$, and $(0,1),(2,3)$ at $180^\circ$. At level $\sqrt3$ only $(2,3)$ survives at $225^\circ$.

The coarse degree of each pair is constant across the entire interval. Pick an odd coarse pair. Over $[90^\circ,180^\circ]$ it decomposes into fine pairs with constant degrees because the two contacts stay strictly beyond $\sqrt5 r$. An odd fine pair must occur at all three earlier angles and have the chosen coarse parent. In this example the parent of $(0,1)$ is $(0,1)$, excluded at the last angle. Hence the full tube has side floor $99\sqrt2/100$. The argument uses degree addition because restricting a connected set to a smaller angle interval can disconnect it.
