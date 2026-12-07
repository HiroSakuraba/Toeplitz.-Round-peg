# v398. Strip width selects the spectral square in the chamber examples

The four small-chamber polygons of [v397](v397-squared-radius-faces.md) each have two small grade-two generators inside the earlier action window. Integrating a direction-dependent bound for the spectral derivative excludes both, along with every other small square on the four examples. The larger square is the unique possible geometric carrier. The same argument gives a limit theorem for bounded-length families approaching a rectangle.

## The integrated strip bound

Let a Jordan boundary lie in a rectangle of width $w$ and height $h$, with $w\ge h>0$. Let $A$ be its interior area. For the upper spectral value at the square angle, define
$$
U(w,h)=\tfrac12\left[(w^2+h^2)\arctan(h/w)+h(w-h)\right].
$$
Then $A/2\le\ell_2(\pi/2)\le U(w,h)$ for a smooth generic curve. The bounds pass to the PL spectral invariant and to each registered area-convergent spectral limit of v318, with the containing box taken on the limiting curve. A different orientation of the box may improve the result.

**Proof.** For $0<t\le\pi/2$, the vertices of an inscribed rectangle are $c\pm u,c\pm v$ with $|u|=|v|=q$ and angle $t$ between the two diagonal directions. Its vertical extent is $2\max(|u_y|,|v_y|)$. The acute angular distances of the two lines from horizontal cannot both be less than $t/2$, by the triangle inequality on unoriented lines. Consequently
$$
q^2\le\min\left\{(w^2+h^2)/4,\ h^2/[4\sin^2(t/2)]\right\}.
$$
The diameter bound supplies the first term. At almost every angle the upper spectral derivative equals the squared circumradius of some inscribed rectangle. Integrate from $0$ to $\pi/2$ using absolute continuity and $\ell_2(0)=0$. The crossover occurs at $t_*=2\arctan(h/w)$. Above $t_*$, the antiderivative is $-(h^2/2)\cot(t/2)$. Substitution gives $U$. Subadditivity at $\pi/2+\pi/2$ supplies the lower bound. Smooth approximants lie in boxes enlarged by their registration error. The expression is continuous in both dimensions, so passage to the limit preserves the inequality. For the PL invariant one can use area-preserving admissible rounded approximations and sufficiently small generic perturbations. [Greene–Lobb, derivative property and proof of Theorem B](https://arxiv.org/html/2604.17116v1#S2) · [PL extension, §3.4](https://doi.org/10.4171/cmh/619) · [v318 envelope](v318-v322-support-free-spectral.md)

**Geometric area test.** Put $x=w/h$ and let $D=wh-A$ be the missing area in the containing rectangle. Then
$$
A-U=h^2 g(x)-D,\qquad g(x)=\tfrac12[x+1-(x^2+1)\arctan(1/x)] .
$$
Here $g(1)=1-\pi/4$, $g'(x)=1-x\arctan(1/x)>0$, and $g(x)\to1/2$ as $x\to\infty$. In particular, $D<(1-\pi/4)h^2$ already implies a strict gap below $A$. This excludes endpoint saturation in v327 for curves meeting the test. For an irregular boundary, the remaining interior-action winding obstruction can still occur. A positive area gap alone does not bound the radius of every generator.

## Why a finite census can identify the upper carrier

For a PL Jordan curve take registered area-convergent smooth roundings with uniformly bounded length, for instance finite corner roundings with arbitrarily small generic perturbations. The boundary integral primitive $F(t)=\int_0^t (x\,dy-y\,dx)/2$ then converges uniformly along the registration. To see this, expand the difference of the two integrals and integrate by parts on the terms containing the differential of the difference. The bound is a constant times the uniform error times the sum of the lengths and the bounded endpoint norms. Continuous bounded-variation parameterizations suffice. Reversing orientation or changing the return-path lift only changes the sign convention or adds an area multiple in the residue test below.

Consider carriers on these roundings at angles tending to $\pi/2$. The uniform diameter Lipschitz bound in angle and the strip estimate at $\pi/2$ force every limiting action $L$ into $[A/2,U]$. At a square $Q$ let $\delta(Q)$ be the distance of the alternating sum of its four corner primitives to $A\mathbb Z$. Either diagonal choice gives the same distance. The two-return-arc formula and uniform convergence imply $\operatorname{dist}(L,A\mathbb Z)=\delta(Q)$ on passing to limiting contacts. If all corners collapse, their parameters approach the same point on the circle by injectivity, and the residue distance tends to zero, including across the registration seam. When $U<A$ this is impossible. A noncollapsed limit is a geometric square. Since $A/2\le L<A$, it follows that $L=A-\delta(Q)$. Thus filtering the entire geometric census by $A-\delta(Q)\le U$ loses no limiting upper carrier. This step uses neither an integer grading nor a numerical choice of action lift. [Cap formula, v323](v323-v327-cap-winding.md)

If the filter leaves exactly one square of side $s_*$, every such sequence of upper carriers converges geometrically to it. Also $\ell_2(\pi/2)=A-\delta(Q_*)$ for the PL extension. On regular angles near the center the simultaneous action/derivative carriers therefore have squared radii tending to $s_*^2/2$ as the approximations refine and the angles approach the center. More explicitly, for any tolerance there is a central interval and an approximation index beyond which every regular derivative is within that tolerance of $s_*^2/2$. Failure would yield a contradictory sequence. Integration and passage to the spectral limit show that the central derivative of the limiting spectral function equals $s_*^2/2$, and the normalized windows $D_m$ of v328 converge to the same value. The interval width in this argument is qualitative.

## Exact census of the chamber polygons

The replay uses v223's complete rational enumeration with repeated edges, both orientations and all cyclic orders. Its cutoff is zero. The routine raises if it meets a positive-dimensional family above the cutoff. In these four runs all 40,392 tested charts per polygon were nonsingular, every census contained five geometric squares, and all contacts of the five were in edge interiors. The action test uses the exact alternating rational primitive of v331 and a rational alternating-series enclosure of the arctangent. No floating point value enters the exclusion. Table entries are rounded for display.

| Chamber scale | Strip upper bound | Smallest upper-action candidate among the four small squares | Selected upper action | Selected side |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 2,580.5503 | 2,723.8917 | 2,303.8744 | 29.997710 |
| 4 | 38,494.8178 | 43,223.4754 | 36,053.5257 | 119.997710 |
| 16 | 604,769.6920 | 691,221.8104 | 576,052.1307 | 479.997710 |
| 64 | 9,631,756.3348 | 11,059,215.1504 | 9,216,046.5507 | 1,919.997710 |

These conclusions identify the carrier as a geometric square and determine the spectral value from its residue. They do not require strip counts in a polygonal Floer differential. [Exact outputs](../results/v398/strip-action.json)

## A rectangle-limit theorem across chamber scales

Let simple curves converge in registration to the boundary of a $w$ by $h$ rectangle, $w>h$, with uniformly bounded lengths and convergent interior areas. For smooth generic curves take upper carriers at angles tending to $\pi/2$. For PL curves use their admissible smooth roundings with uniform length bounds and vanishing errors. Every subsequential limiting carrier is an axis-aligned square of side $h$ and its limiting upper action equals $wh-h^2/2$.

Indeed the strip bound puts every limiting action strictly between zero and $wh$ since $g(w/h)>0$. Primitive convergence excludes collapse as above. An inscribed square on the limiting rectangle cannot touch both vertical ends, because its horizontal and vertical projection lengths agree and $w>h$. Thus its four vertices occupy at most three supporting sides. Two must lie on one supporting line, and they must be adjacent square vertices since a diagonal has the other two vertices on opposite sides of its line. The square is axis-aligned. Its vertical levels must differ by $h$: on each level at least one of its two vertices lies off the single accessible vertical end, hence on a horizontal side. In coordinates with bottom at $y=0$, choose the bottom and top horizontal square edges as return paths along the rectangle boundary. Their absolute combined primitive integral is $h^2/2$, regardless of the sliding position. This is below half the total area for $w>h$. The upper-half action therefore tends to $wh-h^2/2$. Limiting position along the rectangle may vary.

After translating and dividing the v397 chambers by their scale $s$, their base rectangles have dimensions 90 by 30, the chamber footprint has diameter $O(1/s)$, and vertex perturbations have size $O(1/s)$. The perimeters are uniformly bounded after rescaling. Constant-speed boundary registrations converge to the rectangle's constant-speed registration, since the annex arclength after rescaling tends to zero and the remaining corresponding edge lengths converge. The normalized area tends to 2700. Thus throughout this family as $s\to\infty$, upper square carrier side divided by $s$ tends to 30 and upper action divided by $s^2$ tends to 2250. This includes arbitrary diverging scale sequences, beyond the four exact censuses. The area and outgoing-action gap rule out endpoint collapse here. Curves with a large missing-area fraction and approximation sequences with uncontrolled primitive oscillation remain outside this conclusion.

### Replay

From the repository root run the full census with the following commands. A positional argument selects a single scale.

~~~sh
python code/strip_action_v398.py
python -m unittest discover -s tests -p 'test_strip_action_v398.py' -v
~~~
