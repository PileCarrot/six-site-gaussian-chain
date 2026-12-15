# Proof notes for the proposed six-site transition

The independent variables are the six cyclic gaps with sum one, each at least $h=1/1000$. This is a compact simplex. We identify cyclic relabeling and reversal of the gap word. A simultaneous flip of all signs preserves the energy. The following argument is intended for review alongside [the checker](../chains_check.py).

## 1. Energy and comparison

Let $\sigma_j=(-1)^j$ for $0\le j<6$, with $x_{j+6}=x_j+1$. Put $q=e^{-\pi^2/s}$, $w_n=q^{n^2-1}$, $\eta=2\pi h$, and $P_n=\sum_j\sigma_j e^{2\pi i n x_j}$. With directed pair counting and the central self-interaction removed, Poisson summation gives

$$
E_s=1-\frac16\sum_{i,j=0}^5 \sigma_i\sigma_j\sum_{k\in\mathbb Z}e^{-s(x_i-x_j+k)^2}
=1-\frac{2q}{3}\sqrt{\frac{\pi}{s}}Q,\qquad Q=\frac12\sum_{n\ge1}w_n |P_n|^2.
$$

The zero mode vanishes by neutrality. Maximizing $Q$ minimizes $E_s$. Polynomially weighted Fourier sums converge uniformly on the parameter interval, justifying differentiation. The checker bounds $0.33<q<\rho=0.64$ for $9\le s\le22$.

Define $A=(-h,0,h,1/2-h,1/2,1/2+h)$ and let $F$ include all feasible relative shifts of its two triples and their cyclic copies. Write $a_n=2\cos(n\eta)-1$. Shifting the second triple by $u$ radians, with $z=\cos u\ne1$, yields

$$
\frac{Q(A)-Q(u)}{1-z}=\sum_{n\ge1}(-1)^{n+1}w_n a_n^2\frac{1-\cos(nu)}{1-\cos u}.
$$

The first three terms are bounded below by $L=0.9999-2q^3(1+z)+0.999q^8(1+2z)^2$. Here $|a_2|\le1$. Using $1-\cos(nu)\le n^2(1-\cos u)$, $|a_4|\le1$ and $|a_n|\le3$, the absolute remaining sum is bounded by

$$
T=16\rho^{15}+\frac{225\rho^{24}}{1-(36/25)\rho^{11}}<0.026.
$$

Since $6\rho^5<1$, $L$ decreases with $z$ and its value at $z=1$ decreases with $q$. The worst lower bound after subtracting $T$ exceeds 0.17. Thus $A$ is the only maximizing geometry on $F$.

## 2. A short coexistence argument using prior endpoints

Fix the two middle sites near their positions in $A$ and use their relative angle and the four interior angular gaps as local coordinates. At $A$ the partial derivative of $Q$ when increasing any one such gap equals

$$
-2\sum_{n\ \mathrm{odd}} n w_n a_n\sin(n\eta)<0.
$$

Inside the sum the first term exceeds 0.006 and the third is positive. The absolute tail from the fifth is bounded by $15\rho^{24}/(1-1.2\rho^{11})<0.00034$. Continuity and compactness give a common neighborhood of $A$ for the entire parameter interval in which closing any slack interior gap improves the score. Closing the gaps preserves feasibility there. Section 1 handles the remaining relative shift.

Let $D(s)=\min_F E_s-\min_K E_s$ for the full feasible set $K$. Theorems 5 and 6 of [the preceding study](https://github.com/yuri77521/alternating-gaussian-chains/tree/a41420dbe3e3cfa64066db3298a013a9b8baebac) give uniqueness of $A$ at 9 and $D(22)>0$. For $s_*=\inf\{s>9:D(s)>0\}$ take global minimizers along a sequence of strict defeats converging to $s_*$. They stay outside the common neighborhood, including its symmetry copies. A convergent subsequence limits to a global minimizer distinct from $A$. This rules out $s_*=9$. By continuity $D(s_*)=0$, so both geometries coexist. This argument alone does not locate the boundary or exclude later crossings.

## 3. Exhaustion independent of those endpoint theorems

Group neighboring sites at gap exactly $h$ into maximal packed blocks. Their sizes form a cyclic composition of six. The enumeration in **analytic_checks** reduces 32 ordered compositions to 12 types up to cyclic permutation and reflection. The type 33 was treated in Section 1.

For type 111111 each site moves freely. At a local maximum, differentiating twice with respect to the angle of site $j$ gives

$$
\sigma_j V(2\pi x_j)\ge \sum_{n\ge1} n^2w_n,\qquad
V(\theta)=\sum_{n\ge1} n^2w_n\,\mathrm{Re}(\overline{P_n}e^{in\theta}).
$$

The absolute tail from mode 3 is at most $54q^8/(1-(16/9)q^7)<1+4q^3$. Divide by $q^8$ to check at $\rho$. The degree-two truncation would have six alternating signs, impossible for a nonzero trigonometric polynomial of degree two.

For each remaining type a block of size $b$, midpoint $c$ and first sign $\epsilon$ contributes

$$
\epsilon e^{2\pi i n c}\sum_{k=0}^{b-1}(-1)^k e^{i n\eta(k-(b-1)/2)}.
$$

For modes 1 through 9, the sum is positive real for odd blocks, or $-i$ times a positive real for even blocks. Pairing symmetric terms establishes its direction. **amp** bounds the positive magnitude. **weights** collects diagonal terms of $Q-Q(A)$ and pair coefficients. The sign and parity shifts are added *after* multiplying the center separation by $n$.

**check** fixes the first midpoint at zero. Each cyclic midpoint gap is at least $(b_i+b_{i+1})h/2$. Intersecting with these inequalities preserves every feasible point. Actual maximal blocks have strictly slack external gaps, so each block is individually translatable in both directions, including the first by overall translation invariance. Configurations with additional contacts occur in their own types.

**pair_range** bounds the pair score, its first angular derivative at the left center, and the negative of its second derivative. A box is excluded if empty, if the score advantage is strictly negative, if a first derivative excludes zero, or if a second derivative is strictly positive. Children share the split point. The only allowed retained boxes have type 3111, $q\ge0.63$, and

$$
U=\{(c_0,c_1,c_2,c_3)=(0,r,z,t): |c_i-i/4|\le0.001\}.
$$

The [reference trace](../results/reference.txt) gives 245,588 nodes including internal nodes. All 152 retained leaves lie in this same region. The counts are audit information. The validity of the enclosure and exclusion rules is essential.

## 4. Strict concavity and one crossing

In $U$ the triple is at $(-h,0,h)$ and the singletons are at $r,z,t$. Angular pair terms are $-K_p(d)$ on sides of the cyclic quadrilateral and $+K_p(d)$ on diagonals, where $K_p(d)=\sum_{n\ge1}w_na_n^p\cos(nd)$ and $p$ is 1 when the triple is incident and 0 otherwise. **tube** bounds the second derivative of each signed side term above by $-0.90$, each signed diagonal term by $0.30$.

Let $V$ be the sum of squared angular velocity differences along all four sides. Averaging the two paths of length two bounds each squared diagonal difference by $V$. Thus the Hessian quadratic form is at most $-0.30V$, strictly negative after translation is fixed. The unique maximum in $U$ is reflection symmetric, hence of the form $B(r)=(-h,0,h,r,1/2,1-r)$. With angle $2\pi r$ the sum of squared side differences is 4 and the diagonal sum is 4, so the second derivative is less than $-2.4$. At $r=1/4$ the derivative would vanish for a collapsed triple. Its perturbation is at most $2\eta^2\sum n^3w_n<0.002$ using $|1-a_n|\le n^2\eta^2$. This puts the maximum in the interior.

For fixed $X$ in $U$, the second-mode real projection is at least $a_2+3\cos(4\pi h)>3.99$. Write $\Delta=Q(X)-Q(A)$. Even modes do not decrease this difference as $q$ grows. Bound the losses from odd modes by $|P_n(A)|\le6$, using a successive derivative-weight ratio at most $2\rho^7$ from mode 3 onward. Then

$$
\partial_q\Delta\ge\frac32(0.63)^2(3.99)^2-\frac{144\rho^7}{1-2\rho^7}>2.
$$

Taking the maximum over fixed compact $U$ preserves continuity and the uniform lower bound on increments. As $q$ increases with $s$, at most one crossing occurs in the retained range. Below that range Section 3 leaves only $A$.

At $r_0=0.2499989024548$, **crossing** encloses the difference at $s=21.7705678424$ strictly below $-10^{-12}$ and at $s=21.7705678425$ strictly above $10^{-12}$. The absolute angular derivative is below $10^{-8}$. Concavity bounds any gain from optimizing the trial point by one quarter of the squared derivative. This preserves the lower endpoint's negative sign. The upper endpoint is positive already. Section 3 therefore leaves precisely the two competing geometries at the unique crossing.

## 5. Numerical assumptions to audit

The checker uses integer endpoints in units of $10^{-18}$ for center coordinates and $10^{-22}$ for scores and $q$. Between endpoints it encloses the continuum, including internal sine and cosine extrema. Machin's formula bounds $\pi$ by alternating arctangent sums. Cosines use first-quadrant reduction and degree 44 with 40 internal decimal places. The recurrence and rounding bounds are documented beside **co**. The power series error is at most $1.58^{46}/46!$. The outward allowance is two score units per cosine. The exponential used in **qinterval** is enclosed by rational alternating sums.

For comparisons, single-block angular derivatives through order two, individual pair curvatures and the first symmetric-line derivative, the common omitted-mode allowance follows from

$$
36\sum_{n\ge10} n^2\rho^{n^2-1}\le7200\rho^{99}<10^{-14}.
$$

There are 15 unordered site pairs, relative speed at most two along the symmetric line, and the omitted-term ratio is below one half. The program checks finite bounds and reproduces a cover. Mathematical correspondence, derivative conventions and the coverage argument still require review. The separate direct-space regression tests check specific points only.
