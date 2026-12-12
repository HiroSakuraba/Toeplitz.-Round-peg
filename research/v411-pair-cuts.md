# v411. A two-point winding certificate

12 December 2026

Use the notation and deficit assumption of [v409](v409-v410-moving-centers.md). In particular $P=A-J(D-A)$ and $Q=D-J(D-A)$ complete an ordered side. The origin is an interior point with clearance $r$ and the target side is $s=\sqrt2 r$.

**Two-point reduction.** Let $f$ be signed distance to the curve, positive inside, and write $G=(f(P),f(Q))$. Under the deficit assumption the map
$$
           (A,D)\longmapsto(\hat D/\hat A,\ G/|G|)
$$
has mod-two degree one over $(e^{i\alpha},\xi)$ for every $90^\circ\le\alpha\le270^\circ$ and every unit $\xi$. Work on distinct parameter pairs where $G\ne0$. The target set stays away from angular collisions and simultaneous zeros. This gives a way to test an angle using just the ordered pair of source parameters.

**Elimination.** At $135^\circ$ use the positive first axis of $H$ instead of the diagonal in v407. The equations require $C=Q$ and $B$ strictly farther out than $P$ on the same ray. Counting $B$ modulo two gives one precisely when $P$ is inside. The remaining contact $C=Q$ counts crossings of $f(Q)=0$. This is the positive first axis of $G$. To make the reduction for continuous curves, first use regular intersections on generic smooth approximations. One may perturb the $B,C$ copies independently, using the corresponding two signed distances. Ray intersections alternate inside and outside. A transverse contact with the $C$ copy eliminates its parameter with local multiplicity one. Uniform approximation preserves the degrees by the compact zero-free margin at the given angle. Moving the angle and $\xi$ then proves the claim.

**A restricted repair of [v335](v335-even-loop-and-fragility.md).** For a star-shaped radial graph about zero, take $A$ on ray $\theta$ and $D$ on ray $\theta+\alpha$. If $G$ hits zero, the completed side is already long enough. Otherwise even winding of this loop of $G$ proves the size bound. For folded curves the two-point degree uses all branches together. If the entire curve were square-free, $G/|G|$ would be defined on the whole ordered-pair annulus. Its winding on a generator would be odd. Indeed the $135^\circ$ angular fiber represents the generator modulo two, as follows by homotoping the polar map of winding one to the ordinary circle map. A zero-free sub-band alone cannot justify this last argument.

For clarity, in the elimination one may smooth the two source maps first, varying the angle of one slightly to make the angular fiber regular. Translate a smooth Jordan approximation of the $C$ copy generically to make its contacts with $Q$ transverse along that fiber. Then translate the $B$ copy to make the finitely many relevant rays transverse. Smooth Jordan approximations can be taken uniformly in the parametrization by polygonal approximation and rounding. Signed distances converge uniformly since unsigned distances do, and the side of a point is preserved by winding away from the approximation tube. After eliminating at $135^\circ$, even $P=0$ or $Q=0$ is allowed in the two-point problem. Throughout the longer angle interval $|A-D|\ge s$, so $G=0$ is excluded by deficit.

## 1. Certifying a redraw from the reference

Let the reference be a simple rectilinear lattice polygon. Fix registration error $e=1/16$ in each coordinate and an integer $i\ge2$. Set
$$
 r=i/2-e,\qquad s=\sqrt2 r=(i-1/8)/\sqrt2.
$$
Subdivide each edge into steps of length $1/m$, with $m=4,8$ or $16$. The parameter pair torus, including the diagonal, is tiled by products of steps. A tile is **short** if the Euclidean gap between its two closed step boxes padded by $e$ is strictly smaller than $s$. On all other tiles every redraw has chords of length at least $s$.

A grid edge is **safe** if the reference trajectory of at least one completion point has a bounding box at sup distance strictly greater than $4e$ from the reference boundary. Each completion coordinate changes by at most $3e$ under registration. Thus the safe point has the same strict inside or outside sign everywhere along the edge on both curves, by winding during straight interpolation. In particular linear interpolation between the two signed-distance vectors avoids zero there. This needs no embedded intermediate curves.

On a cycle of safe edges compute the total winding of $G$ modulo two on the reference. Count an edge if the first coordinate is safe positive and the second changes positivity between endpoints. To see the rule, shift both coordinates down by a sufficiently small positive amount, retaining every safe sign and every strict endpoint sign. Straighten each edge in its safe half-plane and count intersections with the positive first axis. An edge safe only in the second coordinate has no such crossing. Zero endpoint coordinates count as negative. Interchanging the axes gives an independent count.

**Local certificate.** Mark any collection of long tiles. If their mod-two boundary is safe and has odd winding, every registered Jordan redraw inscribes a square of side at least $s$. Indeed, in the absence of a zero, $G/|G|$ extends over the marked tiles and the total boundary winding must vanish. This argument needs no center.

## 2. A certificate using both parameter seams

**Cut certificate.** Choose a reference interior center whose distance from all padded step boxes is at least $r$. This also gives target clearance and winding. Cut the torus open along both parameter seams at the starting vertex. Lift polar angle continuously along the reference with the same initial value in both coordinates. On each short tile prescribe the bit
$$
 b=\operatorname{round}\big((\theta_D-\theta_A)/(2\pi)\big)\pmod 2
$$
at its lower left corner. Mark tiles arbitrarily subject to those bits, with one meaning marked. Form the mod-two boundary of the marked tiles on the torus and **add both whole seams** modulo two. If this cycle is safe and its winding is **even**, every registered Jordan redraw inscribes a square of side at least $s$.

**Why the rounding is stable.** For a short tile some pair $a,d$ in its padded boxes has $|a-d|<s$. For $0\le t\le1$,
$$
 |(1-t)a+td|^2\ge r^2-t(1-t)|a-d|^2>r^2/2
$$
relative to the center. Each box has diameter at most $\sqrt{(1/4+2e)^2+(2e)^2}<r/\sqrt2$. Thus *every* joining segment misses the center. Opposite directions are impossible throughout the tile and the straight homotopy. The rounded bit stays fixed. Equivalently it is the winding parity of the two prefix paths to the vertices, one reversed, closed by the joining segment. The closing segment takes the principal angular change.

**Proof.** Assume deficit. On the target, the opposite-direction fiber carries odd total winding of $G$ by the two-point reduction at $180^\circ$. More precisely one may approximate the lifted angular difference in turns by a piecewise linear function, retaining its integral jumps on paired seams. Use generic vertex values so the half-integer levels form a cycle transverse to grid edges. This cycle has the stated winding by the degree formula for a regular fiber, or by counting crossings of a generic direction of $G$ on its arcs. Small perturbations preserve this degree by compactness near the angular fiber and preserve rounding on all closed short tiles.

Take the regions where the new rounded lift is odd. Their boundary after projection to the torus is the half-integer cycle plus both seams, since a full traversal changes either lift by one turn up to sign. Add the marked tiles to these regions modulo two. The resulting chain is supported on long tiles, where $G$ avoids zero under deficit. Its boundary is the sum of the angular cycle and the proposed corrected cycle. Their winding parities must agree. The safe-edge computation gives even parity for the corrected cycle, a contradiction.

## 3. Search and independent replay

The [search](../code/pair_cut_v411.py) makes an unsafe edge disappear by requiring its neighboring bits to agree off the seams and disagree on a seam. Propagation determines each connected block up to complementation. A free block containing only long tiles with odd boundary winding gives a local certificate. Otherwise try the prescribed short bits at candidate centers and test the corrected parity. Failure is inconclusive.

The [independent verifier](../code/verify_pair_cuts_v411.py) uses integer coordinates in sixteenths and rational centers. It reconstructs tile boundaries from the [witness table](../results/v411/pair-cuts.csv), checks every required length and lift bit, and computes winding using the positive second axis. Tiles have numbers $an+b$ for step indices $a,b$ starting at zero and $n$ steps. Runs are inclusive. The verifier uses the original fixture generator and simplicity check, with no search or propagation code.

| v341 sample | Local | Cut | Total |
|---|---:|---:|---:|
| Terrain | 223 | 59 | 282 |
| Glued | 184 | 10 | 194 |
| All | 407 | 69 | 476 |

Here $i$ is the fixture's interior square size. At error $1/16$ the [v407](v407-four-ray-degree.md) and [v406](v406-square-in-a-strip.md) union covered 306 at this target. The new certificates cover all 476, with 472 at mesh 4 and four at mesh 8. Replay checks 28,180 boundary edges counted across certificates. This is a finite sample result. There is no proof that either search succeeds on every terrain.

```sh
python code/pair_cut_v411.py | diff - results/v411/pair-cuts.csv
python code/verify_pair_cuts_v411.py
```

[The tube argument in v413](v412-v413-mergers-and-collapse.md) extends these same certificates to unregistered Jordan curves contained in the closed coordinate tube and enclosing an interior point of the reference of sup clearance greater than $1/16$.
