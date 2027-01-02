---
title: "The varying-denominator affine-window relaxation has an attained positive generator"
date: "2 January 2027"
geometry: margin=0.85in
---

# What is optimized

Use the hypotheses and notation of [S23](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.83). The starting point is the S14 certificate with common nonnegative pair weights and gap charges for every ordered site configuration and total pair weight at most two at each lag, not a claim about arbitrary kernels. For a real mass-one generator $p$ on $I=[-1/2,1/2]$, write $F(p)=3-\|p\|_2^2$. The admissible generators have $p\ge0$ and $\|p\|_2^2+\iint |x-y|p(x)p(y)\,dx\,dy<3$. The starting S20 inequality is $F(1-c-r)\ge E(p)$ for $c>d$, with $E$ the S23 full signed quadratic retaining the physical positive-part pair cost and both components of every antiperiodic mode.

S23 used $F\le2$. Now we determine the exact minimum $\eta_*$ of $E(p)/F(p)$ over real signed mass-one $p$ with $F(p)>0$. The minimizer is unique and even; in fact it is positive and satisfies the original generator budget. Directed rational bounds give
$$
0.001119357047693<\eta_*<0.001119357047695.
$$
The resulting lower bound on every admissible method output $2/c$ is $M_*=2/(1-r-\eta_*)$, with
$
2.36424928296492<M_*<2.36424928296495.
$ This is an attained *generator relaxation*, not a construction or an optimality theorem for the all-site certificate. It changes neither the arithmetic lower slope 2 nor its RH-conditional upper bound $2.389446297372029\ldots$.

# One parameter and one root

For $\eta\ge0$ let $\Phi(\eta)=\min_{\int p=1}\{E(p)+\eta\|p\|^2\}-3\eta$. The signed mass-one Hessian bound of S23 is positive, so adding $\eta\|p\|^2$ leaves a unique minimizer; by reflection it is even. The minimum is finite, and its infimum-of-affine representation shows concavity and thus continuity at each $\eta>0$. At any positive root $\eta$, its minimizing $p$ satisfies $F(p)=E(p)/\eta>0$ by the S23 strictly positive energy floor. Every other $u$ with positive denominator satisfies $E(u)-\eta F(u)\ge0$. This proves that the ratio attains its minimum at $p$ and that every positive root is this same number. Strict convexity at the root also proves uniqueness of its minimizer. It is not necessary to presume monotonicity on all of $L^2$: some signed trial densities have negative denominators.

# Modified transmission and multiplier

For reproduction, $d=\pi^2/12$, $L=1/2$, $B(x)=k\cos(kx)/(2\sin(k/2))$, $k=113/50$. Put $t=\pi^2/72$, $\rho=2/k^2$, $B_0=1/2+\cot(k/2)/k$, $a=(1-d)/6$, $\theta=a/(\rho-B_0/3+a)$, $r=t+\theta(B_0/3-t)$, $A=\theta\rho$, $b=(1-\theta)t$, $\gamma=2(1-\theta)$ and $\omega=\pi/d$. For the zero extension set $Up(x)=\sum_j(-1)^j p(x+jd)$ on $[-d/2,d/2]$. Let $N$ be the Neumann Laplacian on mean-zero functions on $I$ and $K$ the antiperiodic inverse of $-\partial_x^2$ on the folded interval. The functional being minimized in the numerator is
$$
E(p)=A\langle p-B,(1-k^2N^{-1})(p-B)\rangle+\langle p,\mathcal H p\rangle .
$$
Here
$$
\mathcal H=bU^*(1-\omega^2 K)U+\gamma R,\qquad (Rp)(x)=\int_I(|x-y|-d)_+p(y)\,dy.
$$
Set $v=p-B$, $-w''=v$, $w'(\pm L)=0$, fixing the even potential by $w(L)=0$. Stationarity of $E+\eta\|p\|^2$ reads
$$
A(v-k^2w)+\mathcal H p+\eta p=\Lambda .
$$
Pair first with the mass-zero $v$ and next with the mass-one $B$; since $B''=-k^2B$ and $w=w'=0$ at the physical endpoints, $\langle B,v-k^2w\rangle=0$. These identities give
$$
E(p)+\eta\|p\|^2=\langle B,\mathcal H p+\eta p\rangle=\Lambda.
$$
Thus the third shooting unknown gives $\Phi(\eta)=\Lambda(\eta)-3\eta$ without quadrature of the optimum.

In the central cell $0<x<d-L$, $(A+b+\eta)P=A(B+k^2w)+b\omega^2z+\Lambda$, where $P=p(x)$. In the overlap $d-L<x<d/2$, put $Q=p(d-x)$, $V=w(d-x)$, $H=B(d-x)$, $J(s)=(L-s)/2+[B(L)-B(s)]/k^2$, $R_1=J(d-x)-V$, $R_2=J(x)-w$. Adding and subtracting the two Euler equations gives
$$
(A+\eta)(P+Q)=A[B+H+k^2(w+V)]+2\Lambda-\gamma(R_1+R_2),
$$
$$
(A+2b+\eta)(P-Q)=A[B-H+k^2(w-V)]+2b\omega^2z-\gamma(R_1-R_2).
$$
The term $\eta p$ adds $\eta$ to both left coefficients, not twice $\eta$ to the difference equation. The unknowns are $w(0),z(0),\Lambda$ and the residuals remain $w-V,\ w'+V',\ z$ evaluated at $d/2$. Here $V(x)=w(d-x)$ and $z$ is the even antiperiodic solution of $-z''=Up$. The complementary case $c\le d$ is covered since $d<1-r-\eta_*$.

# Why the signed optimizer is admissible on the generator side

The directed solver gives $\Phi(.001119357047693)>0$ and $\Phi(.001119357047695)<0$ and encloses all three shooting unknowns *over the entire interval*. Existence of a root follows from continuity. For each of 16 equal closed time cells in each of the central and overlap propagation segments, evaluate the exponential with time enclosed over its **whole cell**, carrying the uncertain root and shooting data. Recover $P,Q$ from the differential equation for $w''=B-P$ and the reflected equation $V''=B(d-x)-Q$. These bounds include both one-sided cell traces at the seam (the density need not be continuous). Reflection covers the other half. The directed results imply
$$
0.2801<p(x)<1.4234\quad\text{a.e.}
$$
Therefore $\|p\|_2^2\le\|p\|_\infty\int p<1.4234$ and the unit-diameter probability measure has mean pair distance at most one. Their sum is strictly below 3, and $F>1.5766$. In fact, if $G(x)=\int_{-L}^x p(s)\,ds$ then $D(p)=2\int_I G(1-G)\,dx\le 1/2$, by writing $|x-y|$ as the length between $x$ and $y$ and applying Fubini. Thus the original budget has margin greater than $3-1.4234-1/2=1.0766$. Restoring positivity and the strict norm-plus-distance budget does not change this minimum. This does not restore all the site inequalities or the information lost by combining them.

# Independent replay and next test

A separate constrained Galerkin implementation integrates the original positive-part kernel over both opposite-sign triangles with moving limits. For each trial ratio it solves a direct mass-constrained matrix problem and zeros the minimized residual, not the shooting multiplier. Fourteen solves (seven polynomial orders at each of two integration orders) converge to the root; the two 36-dimensional optima agree with the directed result within $10^{-13}$. This is corroboration, not an enclosure proof.

For the next test, the uncombined bounds in S19 (1) differ by $a\|p\|^2-2tR_d$, where $a=(1-d)/6$, $t=d/6$ and $R_d=\int p(x)p(x+d)\,dx$ using zero extension. At the numerical minimizer this difference is about $+0.00912639$ before division by $F$. This numerical diagnostic suggests a strict loss from the fixed convex mixture; it is not a certified inequality. Testing another mixture, or proving a sharp joint minimax certificate on the two lattice tests, is distinct from solving the full ordered-site feasibility problem.

A second directed replay used a $10^{-36}$ rounding grid, degree 105 instead of 110, and 24 whole cells per segment. The two endpoint residuals lie in $(2.1952,2.1954)\,10^{-15}$ and $(-1.6257,-1.6254)\,10^{-15}$. Over the entire root interval the shooting determinant is between $2.1434300215534$ and $2.1434300215537$, and the cell enclosures imply $0.3129<p<1.4225$ almost everywhere. These are rational outward inequalities, not signs inferred from a floating-point root. The alternate replay shares the transmission equations with the primary checker; it is not an independent derivation. Only the Galerkin replay uses a distinct formulation.

AI-assisted research draft; no external peer review.
