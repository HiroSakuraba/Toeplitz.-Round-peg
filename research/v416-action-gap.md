# v416. A quantitative action gap and complementary rectangles

12 December 2026 · Analytic research note

This note develops two deductions from [Asano–Ike, *The Rectifiable Rectangular Peg Problem*, v5, December 10](https://arxiv.org/abs/2412.21057v5). Both depend on the preprint and sheaf continuation calculus. The estimates and the doubling argument below require mathematical review. The elementary [v415](v415-paired-rectangles.md) proof is independent.

Normalize enclosed area to $\pi$. Use their angle $\theta\in(0,\pi)$ between the two diagonals and filtration level $a_C(\theta)$ of Section 4. A nonsquare shape admits two complementary angles. A square corresponds to $\pi/2$. We use the following facts.

- Lemma 4.7 of v5 supplies a uniform positive lower bound for smooth images $C_n=\phi_n(S^1)$ when compactly supported Hamiltonian diffeomorphisms $\phi_n$ converge uniformly to a Hamiltonian homeomorphism. The authors identify this lemma as part of the repair to v4 Lemma 4.6.
- Lemma 4.9 gives $0<a_C(\theta)<\pi$ and
  $a_C(\theta)+a_C(\pi-\theta)\le\pi$.
  The end of Theorem 4.1 realizes the level by an intersection of shifted lifts. For smooth curves and the continuous lifts specified below, the positive level excludes the diagonal.
- We use sheaf continuation and microsupport estimates from v5 Sections 2–4 and [Guillermou–Kashiwara–Schapira](https://arxiv.org/abs/1005.1517). All levels below are Asano–Ike levels. The signed count of [Gao, v8](https://arxiv.org/abs/2404.13209v8) and the Greene–Lobb spectral numbers need no identification with these levels.

## 1. An explicit comparison in Lemma 4.7

For the smooth sequence above put $Z=(z_1,z_2)$ and
$$
 d=\inf_n\min_{\|Z\|\le 2,\ |z_1-z_2|\ge1}
        |\phi_n(z_1)-\phi_n(z_2)|,\qquad
 c=\tfrac14\min(1,d^2).
$$
The norm on $\mathbb C^2$ is Euclidean. The compact set stays off the diagonal, so uniform convergence and injectivity of the limit and the finitely many early maps give $d>0$. A single smooth map also suffices. We obtain
$$
 c\theta\ \le\ a_{C_n}(\theta)\ \le\ \pi-c(\pi-\theta).                 \tag{1}
$$
The input $d$ concerns the ambient maps on a compact set. Separation on the boundary alone would require another argument.

**Comparison Hamiltonian.** Let $H=|z_1-z_2|^2/4$. Choose a smooth increasing step $g$ from zero on $[0,1/4]$ to $c$ on $[3/4,\infty)$ with $0<g'<1$ inside the transition. For example convolve a linear ramp from $5/16$ to $11/16$ with a positive smooth mollifier of radius $1/16$. Its maximum slope is at most $8c/3$. Multiply $g(H)$ by a smooth cutoff equal to one on a neighborhood of $\|Z\|\le\sqrt2$ and supported in $\|Z\|<2$. The resulting $G$ satisfies
$$
 0\le G\le H\circ(\phi_n\times\phi_n)
$$
everywhere. It equals $c$ near the antipodal circle in $S^1\times S^1$.

Write $F_0$ for the circle quantization and $E$ for its time-$\theta$ image by $G$. By the lift argument of v5 Lemma 4.7, the continuation of the generator $v$ lifts from some positive level. In detail, near the antipodal circle the lift translates by $\theta c$ and misses the original lift. The class $v\otimes1+1\otimes v$ vanishes on the complement of that circle by retraction to the diagonal. Microlocal composition and Lemma 2.6 give the initial positive lift.

**Extending this lift.** The base flow on the product of circles preserves the midpoint and rotates the difference by angle $\theta g'(H)$ up to orientation. The cutoff has no effect because the total squared norm is preserved. In the transition region the midpoint and difference are nonzero and perpendicular. Returning both endpoints to the unit circle would require the rotated difference still to be perpendicular to that same midpoint. This requires an angle in $\pi\mathbb Z$, impossible for $0<\theta g'(H)<\pi$. At the stationary base points the translation is either zero or $\theta c$. Hence
$$
 SS^\bullet(F_0)\cap SS^\bullet(T_{-s}E)=\varnothing
                   \qquad (0<s<\theta c).
$$
Here the translations are modulo $\pi$. By the positive microsupport estimate for the Hom persistence module used in v5 Section 4, the maps between the lift groups $\mathrm{Hom}(F_0,T_{-s}E)$ are isomorphisms within this open interval. Equivalently, in (2.1) of v5 the local cohomology with support in $[s,\infty)$ changes only at a positive conormal of the time sheaf. The lift thus extends to every $s<\theta c$ with $s>0$. Compare $\theta G$ with $\theta H\circ(\phi_n\times\phi_n)$ as in the last step of Lemma 4.7 and take the supremum. This gives the lower bound. Apply it also at $\pi-\theta$ and use Lemma 4.9 for the upper bound.

## 2. A test against collapse using only rectangle contacts

Use the symmetric area primitive $\alpha=(x\,dy-y\,dx)/2$. A primitive along a positively oriented smooth area-$\pi$ curve gives $f$ modulo $\pi$. For two opposite pairs $P,Q$ of corners put
$$
 \sigma(P,Q)=\sum_{p\in P} f(p)-\sum_{q\in Q} f(q)
                                  \pmod{\pi}.
$$
The order of the two diagonals is the order before and after rotation. Up to one overall sign convention this is the translation residue at a lifted intersection. Indeed switching from $y\,dx$ to $-\alpha$ subtracts $d(xy/2)$ and changes the contact coordinate accordingly. In the symmetric gauge the linear rotation of the difference preserves the primitive on the product, with zero extra translation by homogeneity of $H$. Subtracting the two primitive sums gives the formula. Swapping the diagonals negates the residue in either convention. See also the two-return-arc identity in [v323](v323-v327-cap-winding.md).

Fix $\theta_0\in(0,\pi/2]$. By (1), at every angle in $[\theta_0,\pi-\theta_0]$ on each $C_n$ at least one rectangle satisfies
$$
 \mathrm{dist}(\sigma,\pi\mathbb Z)\ge c\theta_0.                 \tag{2}
$$
If all rectangles of **diagonal less than $s$** in this angle band on every sufficiently late approximation have residue distance strictly below $c\theta_0$, the limiting curve has a rectangle of diagonal at least $s$ at each angle. Take converging quadruples separately at each fixed angle. For a square alone take $\theta_0=\pi/2$ and test only squares.

A sufficient geometric check is the following. For each tested small rectangle of half-diagonal $q$, join each of the two rotated endpoints back to its original endpoint along the curve, then close by the straight chord. Let $W_1,W_2$ be the two winding functions. Suppose the paths and chords lie in a common disk of radius $\rho$ and $|W_1+W_2|\le m$ almost everywhere. The chord integrals in symmetric coordinates about the center sum in absolute value to $q^2|\sin\theta|$. Green's formula gives the sufficient inequality
$$
                       s^2/4+\pi\rho^2m<c\theta_0 .
$$
The two arcs may be chosen separately for every rectangle. For example, if each chord meets its return arc only at the endpoints, $m=2$ works. For a square-free limit, every sequence as in Section 1 must instead have shrinking squares satisfying (2) at every late stage. Their short parameter returns shrink by uniform convergence and injectivity of the limit. Their joint signed winding must then reach at least $(c\pi/2-q^2)/(\pi\rho^2)$ in essential supremum. The [v324 spiral](v323-v327-cap-winding.md) explains why small diameter alone cannot bound this winding.

## 3. A doubling criterion for continuous lifts

Suppose $C$ has image of planar measure zero and admits a continuous Legendrian lift in the sense of v5 Definition 1.1. Thus after area normalization smooth approximating curves and their primitives converge in registration. By v5 Propositions 2.3 and 5.1 and the proof of Theorem 1.3, the microsupport of the limit lies on the limiting lift. In particular the phase formula above holds for the selected rectangles with the continuous $f$.

**Complementary levels.** If $0<\theta<\pi/2$ and
$$
                         a_C(\theta)+a_C(\pi-\theta)<\pi,        \tag{3}
$$
the two selected rectangles are geometrically distinct. Indeed a nonsquare vertex set has a unique input diagonal for the prescribed direction of rotation through $\theta$. Rotation through $\pi-\theta$ giving that same vertex set must start at the other diagonal. The residues would be negatives modulo $\pi$. Both levels are strictly between zero and $\pi$, forcing their sum to be $\pi$.

**Angle estimate.** With $M=\mathrm{diam}(C)^2/4$,
$$
        0\le a_C(t+h)-a_C(t)\le Mh \quad (0<t<t+h<\pi).          \tag{4}
$$
Here are the continuation details used in this step. The forward map carries lifts at $t$ to lifts at $t+h$. For the reverse estimate cap $H$ smoothly by a function $p(H)$ equal to $H$ near $[0,M]$ with $0\le p(H)\le H$ and $p(H)\le M+\varepsilon$. On the microsupport of the propagated object the two flows and contact lifts agree, since $H$ is conserved. More explicitly $H-p(H)$ commutes with $p(H)$ and vanishes on a neighborhood of that microsupport. Its continuation is an isomorphism there on the propagated object by the sheaf non-characteristic deformation lemma (the time covector is zero on the transported support). Thus continuation by $p(H)$ for the extra time $h$ identifies with continuation by $H$. One can localize the flows to a common compact neighborhood of the swept microsupport by the same argument. Comparison of $p(H)$ with the constant $M+\varepsilon$ gives a morphism back to the time-$t$ object translated by $h(M+\varepsilon)$, whose composite with forward continuation is natural translation. A lift at $t+h$ therefore gives a lift at $t$ losing at most $h(M+\varepsilon)$. Take suprema and let $\varepsilon$ decrease to zero.

**Consequence.** If no square on $C$ has $\sigma=\pi/2$ modulo $\pi$, there are two geometrically distinct rectangles of each sufficiently near-square nonsquare shape. In fact write $a_*=a_C(\pi/2)$. Lemma 4.9 gives $2a_*\le\pi$, and the phase exclusion makes this strict. By (4), (3) holds whenever
$$
               0<\pi/2-\theta<(\pi-2a_*)/M.
$$
If all square residues have distance at least $\eta>0$ from $\pi/2$ modulo $\pi$, the interval $0<\pi/2-\theta<2\eta/M$ suffices. A positive $\eta$ exists under the exclusion by compactness, including collapsed configurations of residue zero.

The selected rectangles also have a uniform positive diagonal bound on any closed angle band inside $(0,\pi)$ by monotonicity, Lemma 4.9 and uniform continuity of $f$ modulo $\pi$. Explicitly let $\omega_f(s)$ be the largest circular distance of the primitive values of two curve points at Euclidean distance at most $s$. If $2\omega_f(s)<a_C(\theta_0)$, both complementary selections have diagonal greater than $s$ throughout $[\theta_0,\pi-\theta_0]$. Indeed every input endpoint is within the diagonal length of its output endpoint. This permits coalescence at a single positive-size square.

**Example with explicit tolerances.** Take the area-$\pi$ ellipse $(\sqrt2\cos t,\sin t/\sqrt2)$. Its primitive is $t/2$. It has one square, with vertex parameters $\beta,\pi-\beta,\pi+\beta,2\pi-\beta$ where $\beta=\arctan 2$. The smaller residue representative up to sign is $\pi-2\beta$. Gao already covers all smooth curves. Here is a neighborhood allowing continuous lifts.

Let $L=\operatorname{diag}(1/\sqrt2,\sqrt2)$ and $E(t)=(\cos t,\sin t)$. Under the hypotheses of Section 3 suppose for some registration and additive constant on $f$,
$$
 |L\gamma(t)-E(t)|\le 1/100,\qquad
 \mathrm{dist}(f(t)-t/2,\pi\mathbb Z)\le 1/100.
$$
Then each ratio $1<r\le3/2$ occurs at least twice. We verify the square phase gap $\eta=0.45$ in radians.

Write a square as $p\pm u,p\pm Ju$ with $q=|u|$. Put $A=Lp$, $U=Lu$, $V=LJu$ and $\delta=0.01$. For $q\le0.4$, adjacent vertices have corresponding unit circle points at distance at most $2q+2\delta$. Match each vertex of one diagonal to an adjacent vertex of the other. The distance of the residue to zero modulo $\pi$ is at most $2\arcsin(0.41)+0.04<0.90$.

For $q>0.4$, the four vectors $A\pm U,A\pm V$ have norms in $[1-\delta,1+\delta]$. Taking opposite squared differences gives $|A\cdot U|,|A\cdot V|\le\delta$. The smallest singular value of the matrix with columns $U,V$ is $q/\sqrt2$, so $|A|\le2\delta/q<0.05$. The opposite squared averages give
$$
 P=|U|^2+|V|^2=\tfrac52q^2\ge 2(0.99^2-0.05^2)>1.95,\qquad
 \big||U|^2-|V|^2\big|\le0.04.
$$
Since $|\det(U,V)|=q^2$, the sine of their angle is at most
$$
 \frac{0.8}{\sqrt{1-(0.04/1.95)^2}}<0.801.
$$
For the directions of $\pm U,\pm V$ with the ideal half-angle primitive, the residue is their inter-diagonal angle up to sign modulo $\pi$. Its distance from $\pi/2$ exceeds $\arccos(0.801)>0.63$. Each actual unit vector $E(t)$ lies within $0.06$ of its corresponding signed vector, hence its angular error is at most $\arcsin(0.06)$. The residue error is at most $2\arcsin(0.06)+0.04<0.17$. Both cases therefore give the claimed gap.

Finally $M\le 2(1.01)^2<2.05$, and the deviation from a square at ratio $3/2$ is $\arctan(5/12)<0.9/2.05$. The conclusion follows by (4).

## 4. Remaining issue

The frame proof gives two rectangles through a geometric restriction. The analytic proof uses complementary action levels and control of a lift. The new uniform action estimate does not itself bound the size of its realizing rectangle. For general Jordan limits the outstanding step in this argument is to rule out the concentrated winding in Section 2 for the selected squares. In particular, the two geometric solutions from v415 have no established identification with the two analytic selections.
