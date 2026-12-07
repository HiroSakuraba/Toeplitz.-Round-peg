# v397. A local square theorem for strongly winding arms

Benjamin John Schulz research program · working proof for review

The December v396+ brief proposes passing from power laws to squared radius, using level three at contact, controlling continuous twists by their oscillation, and detecting new squares at radial folds. The first three proposals admit a common proof for one choice of labels. Only one corner is assigned to the twisted arm. This makes its entire angular uncertainty at most a half-turn. A three-dimensional box with strict face signs then gives a square even if the twist oscillates arbitrarily fast. The same box gives a different square with all four vertices on the backbone. The proof below assumes a local curvature and resonance condition on the backbone. A curve with infinite winding need not satisfy it.

## 1. The mixed difference and its error

Center all radii at the accumulation point. Rotate and scale a square so that its first corner is $A=1$. Write $B=1+w$, $D=1+iw$, $C=1+(1+i)w$ and $R=r_A^2$. Put $h=|B|^2-1$ and $k=|D|^2-1$. Then $|C|^2=1+h+k$. For $h,k<0$, the alternating sum of the four backbone angles, in the order $C-B-D+A$, is exactly
$$
H=R^2 hk\int_0^1\int_0^1 f''(R(1+sh+uk))\,ds\,du .
$$
This follows by two applications of the fundamental theorem of calculus. The first-order cancellation also holds for rectangles with perpendicular adjacent edges. The mixed-difference idea for powers was already in [v386](v386-smooth-cores.md).

For $f\in C^3$ the error upon replacing the average by $f''(R)$ is at most $R(|h|+|k|)\sup_I|f'''|/2$, where $I=[R(1+h+k),R]$. Multiply by $R^2|hk|$ to get the absolute error in $H$. For $f'<0<f''$, put $W=-Rf'$, $K=Rf''/(-f')$ and $S=W/K=f'^2/f''$. A bound $E$ for $|Rf'''/f''|$ on $I$ gives a multiplicative enclosure $\exp(\pm E|\log(1+h+k)|)$ for the curvature ratio. In these coordinates $Rf'''/f''=RK'/K-K-1$. Two numbers measured only at $A$ give no such enclosure. A smooth bump supported away from the anchor can alter curvature inside the annulus while every derivative at the anchor stays fixed. Direct bounds for $f''$ suffice with only $C^2$ regularity.

## 2. A box theorem for one twisted corner

Take angles $f(R)$ and $f(R)-\pi+\phi(\sqrt R)$ on the two arms. Let $f$ be twice continuously differentiable with $f'<0<f''$ on the sampled radii, and let $\phi$ be continuous with $|\phi|<\pi$. For an integer $m\ge1$, assume a compact radial path of anchors $R$ with endpoint values $S_{\rm first}\le\pi m^2/2$ and $S_{\rm last}\ge4\pi m^2$. The path can run inward. At each anchor put $d=2\pi m/W$. Assume throughout the path

- $1.1d\le0.02$.
- On $[R(1-2.2d),R]$, each of $f'(s)/f'(R)$ and $f''(s)/f''(R)$ lies in $[0.95,1.05]$.
- Both prescribed arms exist on all radii used (only the backbone is needed for the same-arm conclusion).

**Theorem.** The box contains a square with $A,B,D$ on the backbone and $C$ on the second arm, and a square entirely on the backbone. Each associated system has absolute box degree one. This asserts existence and allows multiple roots. The proof handles repeated offsets $m,m$ on the two adjacent vertices. The four points are distinct.

**Coordinates.** Set $h=-du$, $k=-dv$, $0.9\le u,v\le1.1$. The near-anchor inverse is
$$
a=2+h+k,\quad z=\frac{h^2+k^2}{a+\sqrt{a^2-2(h^2+k^2)}},\quad
w=(h-z)/2+i(z-k)/2.
$$
Indeed $z=|w|^2$ solves $z^2-az+(h^2+k^2)/2=0$. Here $a\ge1.96$, $0<z<0.001$, and the real and imaginary parts of $w$ have absolute value below $0.011$. The three principal arguments $b=\arg B$, $e=\arg D$, $c=\arg C$ have absolute value below $0.1$ throughout. The physical vertices are obtained by multiplying by $\sqrt R\exp(if(R))$. In particular the side $\sqrt R|w|$ is strictly positive, and the square cannot collapse on this fixed compact box.

**First two faces.** Use residuals $f(R(1+h))-f(R)-b-2\pi m$ and $f(R(1+k))-f(R)-e-2\pi m$. The increment divided by $2\pi m$ lies in $[0.95u,1.05u]$ for the first residual, and analogously for $v$. At $u=0.9$ the first residual is negative, and at $u=1.1$ it is positive since $2\pi(1-0.945)>0.1$ and $2\pi(1.045-1)>0.1$. The same bounds hold on the two $v$ faces.

**Radial faces.** Put $\eta=c-b-e$. For the mixed-arm system use $H-\eta-(3\pi-\phi(r_C))$. At a simultaneous zero the total angular offset at $C$ is $2\pi(2m+1)+\pi-\phi(r_C)$ relative to $A$ after removing $c$. This is exactly the stated second-arm contact. For the same-arm system replace the parenthesis by $2\pi$, which assigns offset $2m+1$ full turns to $C$. On the first radial face,
$$
H\ge0.95(0.9)^2\,4\pi^2m^2/S\ge6.156\pi.
$$
On the last face, $H\le1.05(1.1)^2\pi=1.2705\pi$. Both targets lie in $[2\pi,4\pi]$, and $|\eta|<0.3$. The residuals have opposite strict signs. Linear homotopy to the corresponding signed coordinate functions preserves every face sign. Their degree is a unit, hence so is the box degree, by the Poincaré–Miranda argument.

This proves the one-corner conclusion for arbitrarily rough **continuous** twists without even a small oscillation bound. A sign flip of the twist on every annulus is harmless in this pattern. With three twisted corners the alternating sum can approach $3\pi$ if their values vary independently, so the same level-three margin need not hold. In general a local modulus also gives $|\phi(r_i)-\phi(r_j)|\le\operatorname{osc}_I\phi$ for corners on the same sampled interval. One must retain the unpaired constant twist in an odd alternating sum. For example $\sin(r^{-\beta})$ has local oscillation bounded by the smaller of 2 and $\beta(\inf_I r)^{-\beta}$ times the logarithmic width. Whether this tends to zero depends on both radius and width.

## 3. Four non-power examples and the scope of the theorem

Set $t=-\log R$ and $f(R)=g(t)$. Then $W=g'$, $K=1+g''/g'$, and $S=g'/K$. The replay constructs and verifies endpoint brackets for $m=4096,8192$ for every row. Small physical radii are represented by $t$ throughout.

| Profile in the brief | $g(t)$ | Growth used in the proof |
| --- | --- | --- |
| Log-squared | $50t^2$ | $S\sim100t$ |
| Power-log | $t e^t/2$ | $S\sim te^t/4$ |
| Drifting exponent | $e^{3t/4}+e^{11t/10}/2$ | $S$ is asymptotically a positive multiple of $e^{11t/10}$ |
| Super-polynomial | $\exp(3e^{t/8})$ | $S\sim g$, $W=g\log(g)/8$ |

**Infinitely many labels.** For large $m$ choose anchors with $S=(0.49\pi)m^2$ and $S=(4.1\pi)m^2$ on the eventual increasing branch. Eventual increase follows by differentiating the displayed elementary functions (for the exponential mixture the dominant term also dominates each derivative). In the first three rows $W\asymp m^2$ on the bracket. The logarithmic derivatives in $t$ of $-f'=e^t g'$ and $f''=e^{2t}(g'+g'')$ are bounded there, so their relative change over $-\log(1-2.2d)=O(1/m)$ tends uniformly to zero. In the last row $W\asymp m^2\log m$, both logarithmic derivatives are $O(\log m)$, and the product with the sampled width again tends to zero. Thus all sufficiently large labels work, with anchors approaching zero. A fixed square has only finitely many ordered anchor assignments, hence unbounded offsets give infinitely many distinct squares. These are restricted local existence theorems. They supply neither every label of v396 nor a universal size in terms of the whole curve.

The interval replay uses $t\ge1$. A common logarithmic derivative bound of 4 suffices in the first three rows: for example in the mixture both $g'$ and $g'+g''$ are positive sums of exponentials of rates at most 1.1. In the last row $z=3e^{t/8}$ gives $g''/g'=(z+1)/8$ and $(\log(g'+g''))'\le(z+2)/8$. The code evaluates this at the farthest sampled $t$. Outward-rounded inequalities alone accept the proposed endpoint pairs. These bounds also explain why controlling $K$ without controlling resonance is insufficient: for $f(R)=-c\log R$, winding diverges but $W=S=c$ and $K=1$. There is no large-$m$ radial bracket.

## 4. What happens beyond the reported contact wall?

For $f(R)=1/R$ and $\phi(r)=\pi-r^\beta/2$, the same one-corner system at level one has target $(R(1+h+k))^{\beta/2}/2$. There is an explicit existence argument for every fixed $0<\beta<2$, including the range beyond $2/3$ in the attachment.

In fact
$$
H=\frac{hk(2+h+k)}{R(1+h)(1+k)(1+h+k)},\quad
\eta=-\arg\left(1+iw^2/C\right).
$$
Choose the two radial faces by $16\pi^2m^2 R^{1-\beta/2}=1/2,2$. On the path between them, $R\asymp m^{-2/(1-\beta/2)}$, $d=2\pi mR\to0$ uniformly. The first two face signs persist by the derivative ratio as before. Uniformly over the box $H=8\pi^2m^2 Ruv(1+O(d))$, the target is $(R^{\beta/2}/2)(1+O(d))$, and $|\eta|=O(d^2)=O(RH)$. Consequently $(H-\eta)/\text{target}$ equals $(16\pi^2 m^2 R^{1-\beta/2})uv(1+o(1))$. On the two faces the limiting ranges lie strictly below and above one. The same degree argument applies. This proves existence for sufficiently large $m$ at each fixed exponent. It gives no assertion for other corner patterns or at $\beta=2$.

A separate 80-decimal-digit root calculation at $m=256$ compares levels one and three for $\beta=0.7,1,1.3,1.5$. At $\beta=1.5$ the two anchor radii are about $9.34\times10^{-15}$ and $1.10\times10^{-3}$. The largest recorded normalized residual across the eight runs is below $10^{-58}$. These are numerical controls. The face proof supplies existence. The attached HTML summarizes 663 float64 tasks, including 111 determinant sign changes. It supplies neither their continuation code nor individual branch histories, so those counts are author-reported.

## 5. Folds and the proposed global dichotomy

On a fixed oriented chart a continuous Jacobian determinant cannot change sign on a regular branch. A change in the computational chart, including a reversal in a radial inverse, may change a reported sign. Even a singularity in a fixed chart does not establish a pair birth. To classify a simple fold for $F(x,\lambda)=0$ check rank defect one, left and right null vectors $l,v$, and nonvanishing of both $lF_\lambda$ and $lD^2_xF[v,v]$. Track via pseudo-arclength in regular arm parameters, order corners consistently, and enclose a neighborhood or the boundary degree before assigning events. Endpoint signs alone cannot classify the 111 cases.

**Counterexample to the amplitude implication.** On $0\le t\le8\pi$ take polar angle $t$ and radius $r(t)=1000-t-t^2/10000+8\sin(2t)$. It is positive with repeated radial folds and oscillation amplitude 8 greater than the inter-turn spacing. Yet $r(t)-r(t+2\pi)=2\pi+(4\pi t+4\pi^2)/10000$ is strictly increasing wherever both sides exist. All turns are disjoint because the same-angle radial order is strict. Thus fold amplitude alone cannot force a stationary *radial* inter-turn gap. A proof using v381's normal gap needs its own graph, turning and endpoint hypotheses. Small registered perturbations preserve degree on a fixed regular configuration box when their induced residual perturbation is below the boundary margin. A specified fraction of turn spacing gives no such margin without an estimate.

**A sufficient condition for actual radial folds.** On a fixed certified box, allow a little extra radial domain on each arm. Parameterize the unperturbed arms by squared radius. Add an independent small variable $e_i$ at each of the four corner radii, so the contact parameters are $s_i=R_i+e_i$, and allow a common rotation error $a$ in the physical square relative to its anchored rotation. Match each corner to its parameterized arm by squared radius and by angle in the continuous lifted chart with the prescribed turn number. At the backbone the four radial residuals equal $e_i$. At $e=0$ the angular residual at $A$ fixes $a=0$, and row subtraction gives the three box residuals above (up to sign). This enlarged eight-variable map has absolute degree one: subtract $a$ multiples or use triangular elimination, then homotope the angular evaluation from $R_i+e_i$ to $R_i$ keeping the radial equations fixed. At every possible zero $e=0$ already, so this homotopy has no boundary zero. Take the extra intervals centered at zero, smaller than the domain slack, and the rotation interval shorter than a half-turn. The compact enlarged boundary thus has a positive residual margin. A sufficiently small registered perturbation of the arms preserves it even when their new radial functions fold. The polar-angle perturbations have consistent small lifts because the sampled radii are bounded away from zero. This proves local persistence on each box. The margin may shrink from one label to the next.

Infinite winding itself also fails to imply radial monotonicity. Take $r(t)=e^{-t}(1+0.2\sin(10t))$ and its half-turn copy. Both wind into zero, have infinitely many radial reversals, and stay disjoint: at angular separations that are integer multiples of $\pi$, their sinusoidal factors agree and the exponential radii differ for distinct parameters. They can be closed outside their tails (or joined by the initial outward continuation) into a Jordan curve. For example extend both arms back to an outer local maximum dominating the later tail and join along its circle. This exhibits the missing high-winding subclass in a proposed dichotomy. Bounded angular oscillation also provides no quantitative tangent-turning or spectral estimate here.

## 6. Direct tests of the two global avenues

**Small grade-two candidates on non-winding polygons.** Attach a small chamber to a $90s$ by $30s$ rectangle through a neck of width three. The code fixes a rational perturbation of each corner of magnitude below 0.02. A central disk of radius $15s-1$ survives since the old center has clearance $15s$ and the perturbed boundary is registered within 0.02 with unchanged winding there. Use v331's search for candidates, rational contact certification, and existing grading and real-action routines. At each $s=1,4,16,64$ two distinct small squares have a regular grade-two generator in the upper action window. The JSON records their rational vertices, squared sides and computed actions. At $s=64$ the inradius exceeds or equals 959 while both sides are below 7. The witness search suffices for existence. The Maslov calculation uses v331's numerical angle routines and integer-rounding checks. Carrying the global homology class would require further evidence. This experiment defeats the proposed use of grading and real action alone to identify all small candidates on these fixtures.

In v331's original 30-turn census the 158,721 figure counts residue survivors. The integer stage evaluates 25,730 generic real-window generators and 96 vertex cases, sampling smoothings for the latter. That exclusion is established numerically on its tested family. [v331 census](v331-residue-census.md)

**Grid disk search.** Sample 256 three-slab and 256 four-slab simple orthogonal polygons with every adjacent roof and floor height different. They have exactly 12 and 16 corners respectively. Roof and floor on each slab contain the disk centered at the origin of radius $r$, by choosing heights at least the ceiling of the disk's maximum ordinate there. The whole polygon lies in a strip of height $2r$, so the inradius equals $r$. Enumerate every lattice boundary side vector and both square completions. The grid maximum theorem identifies the resulting maximum with the unrestricted boundary maximum. The smallest observed $M/r$ values were $11/7$ and $\sqrt{305}/11$. They exceed the strongest earlier adverse examples. This selected finite search supplies no universal floor and suggests varying the placement of the inball and necks before expanding this sampler. [Pettersson–Tverberg–Östergård, Theorem 2](https://doi.org/10.1007/s00454-014-9578-5) · [v358](v358-any-number-of-roof-notches.md)

**Research decision.** The local face theorem and level-one contact estimate are ready for independent proof review. For general Toeplitz, the global program still needs either a geometric size bound or a way to recognize the homology carrier. The small-chamber witnesses provide a discrimination test for either claim. The local results handle neither arbitrary non-monotone winding nor rough-everywhere Jordan curves.

### Replay

Run from the repository root with Python, mpmath and NumPy.

~~~sh
python code/spiral_faces_v397.py
python code/global_controls_v397.py
~~~

The first script checks eight local boxes and recomputes eight high-precision roots. The second reuses the existing v331 routines and replays the two global controls. Outputs are in [spiral-faces.json](../results/v397/spiral-faces.json) and [global-controls.json](../results/v397/global-controls.json).
