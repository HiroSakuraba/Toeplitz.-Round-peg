# v415. Two rectangles from one large-square degree

12 December 2026

[Zhen Gao's December 5 revision, Theorem 1.1](https://arxiv.org/abs/2404.13209v8) gives at least two rectangles of every prescribed nonsquare shape on every smooth Jordan curve. When there are finitely many intersections off the diagonal, the end of Section 6 gives two pairs with opposite local intersection signs. This raises a size question for rough limits. Even two distinct solutions on each smooth approximation could both shrink.

Here a single point unused by large rectangles gives a way to distinguish two solutions **on the continuous curve itself**. The hypotheses can be checked on a fixed box, with a lower size bound uniform through the square ratio. The degree argument below is elementary and independent of the analytic argument in [v416](v416-action-gap.md).

## 1. The cut at an unused point

Fix an oriented Jordan parametrization, a span cutoff $T>0$ and $K>1$. Write $D$ for the larger coordinate span. Assume

1. The mod-two degree of geometric squares with $D>T$ is odd, using the cyclic quotient of all counterclockwise square labelings.
2. There is no inscribed rectangle of long-to-short ratio at most $K$ with $D=T$.
3. One point on the curve belongs to no such rectangle with $D>T$, including squares.

**Theorem 415.1.** For every $1<r\le K$ the curve inscribes at least two geometrically distinct rectangles of ratio $r$ above the cutoff. A compact connected set of labeled rectangles above the cutoff spans the interval of side ratios from $1/K$ to $K$, passing through a square. Here a label records the first vertex and then visits the rectangle counterclockwise.

**Proof.** Cut the source circle at the unused point. Of the four cyclic labelings choose the one starting at the smallest parameter in $(0,1)$. Allow arbitrary order of the other three parameters. On this open region of distinct parameters write $A,B,C,D'$ for the images. For $k\in[1/K,K]$ use the four real equations
$$
 A+C-B-D'=0,\qquad D'-A-kJ(B-A)=0
$$
where $J$ is a positive quarter turn. Thus $k$ measures the second side divided by the first. The chosen region also imposes $D>T$. All zeros over this interval stay compactly inside it. Escape would require a collision, a cutoff rectangle or a contact at the cut. These are excluded by positive span and the hypotheses.

At $k=1$ the region represents exactly one sheet over each geometric square near the large zero set. The section on the cyclic quotient becomes the displayed residual in this labeling, up to an invertible linear change of equations. Hence the ordinary degree here is odd modulo two. It stays odd throughout. The compact continuation argument in [v409, Section 4](v409-v410-moving-centers.md) gives a single connected component projecting onto the full interval. Indeed a clopen partition into parts each missing a fiber would force the total degree to vanish.

For the same four vertices the first vertex and counterclockwise successor are determined. Thus the same geometric rectangle cannot occur at both $r$ and $1/r$ for $r>1$. At $1$ the two labels of side ratio coincide. The continuum need not be a graph over the ratio, and two sequences approaching $1$ may approach different squares.

## 2. Explicit angles and lengths in a square frame

Use [v414](v414-central-strip.md) with
$$
 K(\max(b,S-a)+Ke)<F=S-2e.
$$
Suppose the curve meets
$$
 [a,b]\times(S-F/K,F/K).
$$
Every such point is unused above any cutoff $KB<T<F$ by the extremum argument of v414. That argument and the enclosing homotopy give all three hypotheses of Theorem 415.1. For each $1<r\le K$, both rectangles have
$$
 \text{diagonal}\ge F,\qquad
 \text{short side}\ge\frac{F}{\sqrt{1+r^2}}.
$$
Indeed the diameter dominates the larger span. In Gao's convention the acute diagonal angle is $2\arctan(1/r)$. At the endpoint $r=1$ there is a square with side at least $F/\sqrt2$.

On the side-100 notch family in v414 with floor at most 50 and coordinate error 2, both rectangles at $r=3/2$ have short side at least $192/\sqrt{13}$. Every closer ratio up to the square is covered by the same argument. At fixed $r>1$ the two geometric solution sets in this labeling are disjoint compact sets. On a convergent sequence where the target still satisfies the frame and cut conditions one can apply the theorem directly on the target.

## 3. Opposite signed counts

For a fixed cut and $k$, take ordinary integer Brouwer degree on the same labeled region with any consistent orientation of the four parameters and equations. It is an odd integer and is constant throughout the interval. In the alternative convention of starting every nonsquare rectangle with its long side, the two classes then have opposite total signs.

To see the sign, compare $k=r$ with $k=1/r$ by cyclically shifting $A,B,C,D'$ to $B,C,D',A$. Write $M=A+C-B-D'$ and $N=D'-A-kJ(B-A)$. The new residual at reciprocal ratio is
$$
                  (-M,-J(M+N)/k).
$$
Indeed $C-B=M+D'-A$. The output change has positive determinant and the source four-cycle has negative determinant. The starting corner now has two choices opposite one another. Quotient by this half-turn, which preserves both orientations. In each class the cut selects exactly one representative after the prescribed shift or identity. Thus the two contributions in the long-side convention are opposite nonzero integers. This is a statement about the displayed four real equations, without any identification with Floer intersection counts.

The [frame checker](../code/central_strip_v414.py) reports the square result separately when there is no certified cut. An uncut square box, for instance, uses every boundary point in its turning family of squares.

## 4. Exact counts on a tilted notch

Take the width $2/5$ notch centered at 50 with floor $4/5$. Move its eight vertices by at most two units per coordinate, interpolating on each edge. The [census](../code/paired_census_v415.py) gives the exact coordinates in twentieths and starts halfway down the right notch wall. That point is in the unused region. We enumerate all labeled placements of span above 94 with first contact earliest after this cut.

![Two 3-to-2 rectangles and the square on the tilted notch](figures/v415-pair.svg)

| Second side / first side | Positive | Negative | Total degree |
|---|---:|---:|---:|
| $2/3$ | 1 | 0 | 1 |
| $9/10$ | 1 | 0 | 1 |
| $1$ | 1 | 0 | 1 |
| $10/9$ | 2 | 1 | 1 |
| $3/2$ | 2 | 1 | 1 |

On each ordered edge choice the equations are affine. The search keeps repeated edges, uses Cramer's rule with integers and checks singular feasible polytopes at their vertices because span is convex. Any large singular or endpoint solution would stop the count. The [tests](../tests/test_central_strip_v414.py) recheck all actual placements directly and verify the error against the reference.

Each nonsquare shape in the table has four distinct large placements. In the common long-side convention the last two rows reverse sign. The unique large square has side approximately 80.96. For this example **every** sequence of above-cutoff rectangles with ratios tending to one converges geometrically to that square by compactness, the gap and uniqueness. The three panels display selected solutions at fixed ratios.

```sh
python code/paired_census_v415.py
python -m unittest discover -s tests -p 'test_central_strip_v414.py'
```
