# A four-region diagram for the six-site chain

**Computer-assisted proof draft.** The claim concerns exactly six sites in a period of length one, alternating signs, equal Gaussian strengths, $9\le s\le22$ and $0<h\le0.06$. A phase here means a type of minimizing configuration of this finite cell. No thermodynamic limit is taken. The analytic reductions and implementation need independent review.

[中文导读](phase-zh.md) · [Interval cover](../gap_cover.py) · [Boundary comparisons](../gap_curve.py) · [Sample brackets](../results/transitions.csv)

## 1. Proposed result

A contact is a cyclic gap equal to $h$. A block is a maximal run connected by contacts. Up to translation, reflection, cyclic relabeling and simultaneous sign reversal, the proposed list of global minimizers is as follows. Coordinates are taken modulo one.

| Label | Block sizes | Coordinates in cyclic order |
| --- | --- | --- |
| A | 3 + 3 | $(-h,0,h,1/2-h,1/2,1/2+h)$ |
| B | 3 + 1 + 1 + 1 | $(-h,0,h,r,1/2,1-r)$ |
| C | 4 + 1 + 1 | $(-3h/2,-h/2,h/2,3h/2,z,1-z)$ |
| D | 5 + 1 | $(-2h,-h,0,h,2h,1/2)$ |

The free coordinates $r,z$ are uniquely specified by stationarity in the neighborhoods of §4. Two critical pairs $(h_1,s_1)$ and $(h_2,s_2)$ lie in the following **open** intervals.

| Point | Interval for $h$ | Interval for $s$ | Tied types |
| --- | --- | --- | --- |
| T1 | $(0.05627897709,0.05627897710)$ | $(20.9905989974,20.9905989980)$ | A, B, C |
| T2 | $(0.05731881695,0.05731881696)$ | $(20.8534073365,20.8534073390)$ | A, C, D |

For fixed $h$, read from left to right as $s$ increases from 9 to 22. Each arrow is a single boundary on which its two endpoints tie. The exceptions in the last column add exactly one more minimizer. Away from boundaries the listed type is unique modulo the stated symmetries.

| Gap | Sequence | Additional tie |
| --- | --- | --- |
| $0<h<h_1$ | A → B | none |
| $h=h_1$ | A → B | C at the switch |
| $h_1<h<h_2$ | A → C → B | none |
| $h=h_2$ | A → C → B | D at the first switch |
| $h_2<h\le0.06$ | A → D → C → B | none |

![Phase diagram with a magnified view of the two triple points](phases.png)

The curves are numerical illustrations. The left edge shows a limit. The assertion for $h>0$ uses a continuous box cover followed by derivative comparisons. No classification at $h=0$ is asserted.

## 2. Score and three analytic cases

Use the [original energy normalization](proof.md). For $\sigma_j=(-1)^j$, $q=e^{-\pi^2/s}$, $\eta=2\pi h$ and $w_n=q^{n^2-1}$, Poisson summation gives

$$
E_s=1-\frac{2q}{3}\sqrt{\frac{\pi}{s}}Q,\qquad
Q=\frac12\sum_{n\ge1}w_n |P_n|^2,\qquad P_n=\sum_j\sigma_j e^{2\pi i n x_j}.
$$

Thus larger $Q$ wins. The feasible gap simplex is compact. Throughout, $0.33<q<\rho=0.64$. Uniform convergence with polynomial weights permits the differentiations below. Put $a_n=2\cos(n\eta)-1$ and $b_n=1-2\cos(n\eta)+2\cos(2n\eta)$.

**No contacts.** In type 111111 each site moves individually. Its second derivative condition implies
$\sigma_j V(2\pi x_j)\ge\sum n^2w_n$ for $V(\theta)=\sum n^2w_n\operatorname{Re}(\overline{P_n}e^{in\theta})$. The tail starting at 3 has absolute value at most $54q^8/(1-(16/9)q^7)<1+4q^3$ by division by $q^8$ and comparison at $\rho$. The first two harmonics would then have alternating strict signs at six cyclic points. A nonzero degree-two trigonometric polynomial has at most four distinct zeros per period.

**Two packed triples.** With $u$ the angular displacement from antipodal separation and $v=\cos u<1$, the score loss relative to A divided by $1-v$ equals

$$
\sum_{n\ge1}(-1)^{n+1} w_n a_n^2 \frac{1-\cos(nu)}{1-\cos u}.
$$

The quotient in the sum is at most $n^2$. Since $4\eta\le0.48\pi$, $|a_4|\le1$. The absolute tail from mode four is at most

$$
T=16\rho^{15}+\frac{225\rho^{24}}{1-(36/25)\rho^{11}}<0.026.
$$

For $h\le0.03$, $a_1^2>0.93$, $a_2^2\le a_1^2$, $a_3^2>0.46\ge0.46a_1^2$. The lower bound is therefore

$$
a_1^2[1-2q^3(1+v)+0.46q^8(1+2v)^2]-T>0.037.
$$

The bracket decreases with $v$ and, at $v=1$, decreases with $q$ by $6\rho^5<1$. On $[0.03,0.06]$ the checker splits into 30 equal intervals and verifies $a_1^2-4\rho^3a_2^2-T>0.09$ on each. This proves uniqueness in type 33.

**Five plus one.** For $h\le0.03$ compare with a pair of triples having the same angular center separation $d$. The per-mode score difference, before multiplication by $w_n$, is

$$
\tfrac12(1-b_n)^2+(b_n-a_n^2)(1-\cos(nd)).
$$

Here $b_n-a_n^2=-2(1-\cos(n\eta))$ and $|1-b_n|\le3n^2\eta^2$ by the sine product identity. Since $\sum n^4w_n<8$, subtracting the loss for the pair of triples gives an upper bound relative to A of

$$
36\eta^4-2(1-\cos\eta)(1-\cos d)-0.037(1+\cos d)<0.
$$

Indeed $\eta^2<0.036$ and $\eta^2-\eta^4/12\le2(1-\cos\eta)\le\eta^2$. The bound is largest at $\cos d=-1$ and $36\eta^2<2-\eta^2/6$.

For $0.05\le h\le0.06$ the antipodal loss formula for two triples applies with $b_n$ in place of $a_n^2$. On 20 equal subintervals the checker verifies

$$
b_1-4\rho^3\max(0,b_2)-9\rho^8\max(0,-b_3)
-\frac{80\rho^{15}}{1-(25/16)\rho^9}>0.1.
$$

Here $|b_n|\le5$. This singles out D. For the intermediate band the full box cover handles type 51.

## 3. Cover of all remaining configurations

The 32 ordered compositions of 6 reduce to 12 types up to rotation and reversal, as enumerated in [the baseline checker](../chains_check.py). In addition to the three types above they are 6, 42, 222, 321, 411, 2121, 2211, 3111 and 21111.

For each word put the first block midpoint at 0. The cyclic gaps between midpoints satisfy $c_{i+1}-c_i\ge (b_i+b_{i+1})h/2$, with a unit added at wraparound. Here $b_i$ denotes a block size. A maximal block has strictly slack gaps on both sides, so its translation in either direction is admissible. A contact created at an endpoint is treated in a word with fewer blocks. For each individual translation at a maximum, the first derivative vanishes and the second is nonpositive. The first block can also be tested by translational invariance.

For mode $n$ and a block of size $b$, remove $e^{2\pi i n c}$ and the first sign. The remaining alternating sum is real for odd sizes 1, 3, 5, with respective values $1,a_n,b_n$. For even sizes 2, 4, 6 it is

$$
-i\eta n\,\mathrm{sinc}(n\eta/2)\,L_b,\qquad
(L_2,L_4,L_6)=(1,2\cos(n\eta),1+2\cos(2n\eta)).
$$

Here $\mathrm{sinc}(t)=\sin(t)/t$ with value 1 at zero. The real amplitudes after removing the phase may be negative. In the translation tests for an even block divide both derivatives by $\eta>0$ to keep useful bounds as $h$ tends to zero. Only the moving block is divided. Score and Hessian comparisons use unscaled amplitudes.

[gap_cover.py](../gap_cover.py) covers $[0,0.03]$, $[0.03,0.05]$, $[0.05,0.06]$, each with $q\in[0.33,0.64]$. Zero is included in limiting formulas. Midpoint and gap intervals share endpoints at every split. Lower bounds on separations use the lower endpoint of the gap interval rounded down. The score is decomposed into diagonal terms and pairs. For a pair with signed product times weight $p$, the terms in the score, first left derivative and negative second left derivative are respectively $p\cos\alpha$, $np\sin\alpha$ and $n^2p\cos\alpha$. The angle $\alpha$ is $2\pi n(c_j-c_i)$ plus the difference of the parity and first-sign phases. The right first derivative reverses sign.

A box is discarded only if empty, if its score is below one of A or the feasible B trial $r=1/4$, or if one of the necessary derivative tests fails strictly. The two score comparisons have the same variable pair terms, so the smaller upper bound on the constant part suffices. The only accepted residual sets have midpoint zero followed by the coordinates below.

| Type | Floor band | Minimum $q$ | Other midpoint intervals |
| --- | --- | --- | --- |
| 3111 | $[0,0.05]$ | 0.62 | $[.24,.26],[.49,.51],[.74,.76]$ |
| 3111 | $[.05,.06]$ | 0.62 | $[.237,.249],[.49,.51],[.751,.763]$ |
| 411 | $[.05,.06]$ | 0.615 | $[.332,.346],[.654,.668]$ |

All the indicated points are feasible with slack between blocks. The [cover log](../results/gap-cover.txt) records 3,777,030 visited nodes. The localized counts refer to boxes, not to solutions.

## 4. Uniqueness and the reduced scores

Use angular midpoint coordinates. Each edge's second derivative multiplies a squared difference of velocities. The routine **curvature** adds $\pi$ to the phase to bound the actual second derivative from above. For C each edge upper bound is negative. For B let $a,b,c,d,e,f$ be the upper bounds in pair order $01,02,03,12,13,23$. Put $k=-\max(a,c)$ and $m=-\max(d,f)$. On each parameter box the checker verifies

$$
k,m>0,\qquad b<2km/(k+m),\qquad e<(k+m)/2.
$$

For velocities $(0,Y+Z,W,Y-Z)$ the quadratic form is bounded above by

$$
-2k(Y^2+Z^2)-2m((Y-W)^2+Z^2)+bW^2+4eZ^2.
$$

Completing the square proves negative definiteness. Thus each rectangle admits at most one stationary point. Reflection about the first center preserves each rectangle and the score, allowing simultaneous reversal of signs. Its fixed line has the form in §1. The derivative along that line is strictly positive at its lower endpoint and strictly negative at its upper endpoint, verified by **neighborhood**. This yields a unique stationary point on the line. Reflection forces stationarity in the complementary directions. At $h=.05$ the same tests at $.240$ and $.249$ put the B solution inside both rectangles.

Write $t=2\pi r$ and $\phi=2\pi z$. The four Fourier sums are

$$
\begin{aligned}
P_n(A)&=a_n(1-(-1)^n),\\
P_n(B)&=a_n+(-1)^n-2\cos(nt),\\
P_n(C)&=i[2\sin(n\phi)-4\cos(n\eta)\sin(n\eta/2)],\\
P_n(D)&=b_n-(-1)^n.
\end{aligned}
$$

Below $B,C,D$ denote the respective stationary scores **minus** $Q(A)$. The reference score is zero. Strict concavity and the implicit function theorem give smooth branches on the indicated domains. Stationarity removes the angular derivative term when differentiating the optimized score. Set $x=\eta^2$, so $B_\eta=2\eta B_x$.

## 5. Why the order changes exactly twice

[gap_curve.py](../gap_curve.py) uses interval subdivisions to verify the following on entire rectangles. Derivatives in $q$ keep the floor fixed and conversely.

| Domain | Inequalities |
| --- | --- |
| All floors, $.62\le q\le.64$ | $B_x>0,\ B_q>0$ |
| Upper band, $.33\le q\le.64$ | $D_q>0$ |
| Upper band, $.615\le q\le.64$ | $C_q>D_q>0,\ C_\eta>D_\eta>0,\ D_\eta C_q-C_\eta D_q>0$ |
| Upper band, $.62\le q\le.64$ | $B_q>C_q,\ C_\eta>B_\eta>0$ |

The upper band means $0.05\le h\le0.06$. Write $q_s=e^{-\pi^2/s}$. The following additional signs are in **proof_signs**, with arguments in order $(h,q)$.

- $B(.06,.62)<0$, $B(0,q_{22})>0$.
- $C(.06,.615)<0$, $C(.05,q_{22})>0$.
- $D(h,q_9)<0$ on the upper band.
- $B>C>D$ at $(.06,q_{22})$ and $C>\max(B,D)$ at $(.05731,.625)$.

Thus there is a unique zero $q_B(h)$ of B, strictly decreasing for $h>0$. On the upper band C has its own strictly decreasing zero $q_C(h)$. At the entry thresholds $.62$ and $.615$ the respective scores are negative. Where the cover excludes a type we need no assertion about its optimized score.

**First triple.** Along $q_B$, the derivative of C in $\eta$ is $C_\eta-C_qB_\eta/B_q>0$. At the lower $h$ and upper $s$ endpoints of the T1 box, $B>0>C$. At the upper $h$ and lower $s$ endpoints, $B<0<C$. Monotonicity in $q$ gives opposite signs of C on $q_B$. This brackets a unique intersection. The decrease of $q_B$ puts its $s$ coordinate strictly between the quoted endpoints.

**Second triple.** Along $q_C$, the derivative of D is $(D_\eta C_q-C_\eta D_q)/C_q>0$. At the lower $h$ and upper $s$ endpoints of T2, $D<0<C$. At the opposite corner, $D>0>C$. The same argument brackets a unique intersection with $D=0$. At the first triple D is strictly below A. At the second triple B is strictly below A.

**Taking the maximum.** For $h<.05$ only A and B can win. On the upper band, if $h\le h_1$, then $q_B\le q_C$ and D is negative up through $q_C$. B leads after its own zero because $B_q>C_q>D_q$.

For $h_1<h\le h_2$, $q_C<q_B$ and D is nonpositive at $q_C$. C beats D thereafter and remains above B until the unique C to B switch. Indeed $B-C$ increases in $q$ and decreases in $h$, and is positive at $(.06,q_{22})$. If $q_C<.62$, B enters its comparison domain with negative score.

For $h>h_2$, D is positive at $q_C$ and negative at $q_9$, so D crosses zero first. At $q=.625$, C leads B and D throughout this range by the anchor at $.05731<h_2$ and the two gap-derivative inequalities. Since $C-D$ increases with $q$, the D to C crossing lies strictly between $q_C$ and $.625$. B cannot preempt it because $B-C$ is increasing and still negative at the anchor. The unique C to B crossing follows. This also rules out a fourth tied type at either triple. Monotonicity of $q$ in $s$ transfers the ordering to §1.

## 6. Interval details and the small-gap limit

Lengths are integers scaled by $10^{18}$, scores and $q$ by $10^{22}$. The checker uses integer floor and ceiling operations, the [original cosine and exponential enclosures](proof.md), and exact rational comparisons. For cosine it checks both endpoints and all possible extrema. A Machin identity bounds $\pi$. The nine explicit modes use signed interval products. For normalized even-block translations $\mathrm{sinc}(n\eta/2)$ is decreasing on the required interval. Its endpoints use sine bounds and the value at zero.

For modes $n\ge10$, a single score difference has absolute coefficient at most 36. A moving normalized even block has magnitude at most $nb/2$ for size $b$, so the sum of its pair products is bounded by $9n$ before translation derivatives. Consequently the tails of the cover tests, pair curvatures and scalar first angular derivatives are bounded by $2\max(36\cdot10^2,9\cdot10^3)\rho^{99}<10^{-14}$. The ratio of consecutive majorants is less than $1/2$.

For B, write $y=n\sqrt{x}$. One has

$$
\partial_x a_n=-n^2\mathrm{sinc}(y),\qquad
\partial_{xx}a_n=\tfrac12n^4\int_0^1 v^2\mathrm{sinc}(yv)\,dv.
$$

Both sinc quantities decrease for $0\le y\le4$ since $\sin y-y\cos y$ increases up to $\pi$ then stays positive through 4. Partial sums through indices 12 and 13 of the alternating series for sinc enclose the value, with an extra factor $1/(2k+3)$ for the integral. From the Fourier formulas the other first and second derivatives used here have absolute coefficients at most $36n^4$ after allowing powers $q^{n^2-3}$. For example the $q$ derivatives cost at most $n^2$ each, and $|a_{n,x}|\le n^2$, $|a_{n,xx}|\le n^4/6$. The derivative tail is bounded by $2\cdot36\cdot10^4\rho^{97}<10^{-12}$. These are absolute error allowances.

For a parameter box, **enclosure** bisects the angle from each end separately. A new lower bound requires a uniformly positive first derivative and a new upper bound a uniformly negative one. An inconclusive sign never discards a possible root. The adaptive routine divides the parameter rectangle if the required strict inequalities are inconclusive. Failure to certify any box stops the run. The [curve log](../results/gap-curve.txt) prints the signed score intervals in integer units of $10^{-22}$ in B, C, D order.

**A local expansion.** The A to B switch has an even analytic continuation to zero. At $h=0$ the B stationary coordinate is $r=1/4$ by the Fourier formulas. The series in $x$ extends analytically across zero because the Gaussian mode weights dominate the growth of the trigonometric factors even for complex arguments in a small neighborhood. Let $F(x,q,t)$ be the B advantage before optimizing $t$. Along the switch $F=F_t=0$, $F_q>0$, $F_{tt}<0$. Thus

$$
q'=-F_x/F_q,\qquad
q''=-\frac{F_{xx}+2F_{xq}q'+F_{qq}(q')^2-(F_{xt}+F_{qt}q')^2/F_{tt}}{F_q}.
$$

Using $s=-\pi^2/\log q$ and $x=4\pi^2h^2$, **small_gap** gives $s_{AB}(h)=s_0+c_2h^2+c_4h^4+O(h^6)$ with

$$
\begin{aligned}
21.77084992582&<s_0<21.77084992584,\\
-282.104509&<c_2<-282.104508,\\
21123.38042&<c_4<21123.38044.
\end{aligned}
$$

These bounds apply to coefficients only. No error constant for the truncated expansion at a finite gap is claimed.

## 7. Reproduction and limitations

Run the commands in the [README](../README.md) with assertions enabled. The interval calculations require only the Python standard library. Floating-point computations in the plotting and sampling routines have no role in the cover or the slope comparisons. The CSV uses numerical guesses followed by interval checks of the winner at both endpoints. [Direct-space regressions](../tests/test_gap_extension.py) sum periodic Gaussian images with decimal arithmetic at both proposed triples and on both sides of all 31 tabulated switches. For the CSV they use the approximate optimized coordinates. These regressions test consistency and do not exhaust configurations.

The contact-block strategy and prior endpoint results are credited in the [project bibliography](../README.md#provenance-and-limitations). The argument here uses its own cover and comparisons on the stated rectangle. The scope ends at 6% and $s=22$ by choice. No claim of priority, external mathematical review, formal proof, or persistence beyond the stated rectangle is made.
