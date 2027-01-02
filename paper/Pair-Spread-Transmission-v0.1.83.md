---
title: "Retaining the entire pair-spread kernel in the affine-window relaxation"
date: "2 January 2027"
geometry: margin=0.85in
---

# Result

The positive-part pair cost need not be discarded or replaced by an endpoint estimate. Its operator norm is smaller than the weakest Hessian gap. Retaining it therefore gives a strictly convex problem, even for signed real trial densities. The resulting exact minimum satisfies
$$
0.00213698058297685<T_{\rm pair}<0.00213698058297688,\qquad
2.36410712720346<\frac{2}{1-r-T_{\rm pair}/2}<2.36410712720349.
$$
This strengthens the [S22 pure spectral method floor](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.82), which is below 2.362563. The second interval brackets our lower bound on every admissible certificate output, not the infimum of those outputs. The arithmetic lower bound $2$ and the RH-conditional upper bound $2.389446297372029\ldots$ do not change.

# Starting inequality and coercivity

Use the [S20 hypotheses and physical-space inequality](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.80): the input is a real nonnegative unit-mass density on an interval of length one, satisfying the S14 norm-plus-pair-distance budget, with common nonnegative pair weights and gap charges for all ordered site configurations and pair-weight sum per lag at most two. The global inequalities defining that certificate class are not replaced by mere Fourier constraints. More precisely, $p\ge0$, $\int p=1$, and $\|p\|^2+D(p)<3$, where $D(p)=\iint |x-y|p(x)p(y)\,dx\,dy$. Write $q(s)=|\int p(x)e^{isx}\,dx|^2$. The same nonnegative $w_{ij},g_i$ on a fixed finite ordered configuration length must obey $\sum_{i<j}w_{ij}q(s_j-s_i)+\sum_i g_i(s_{i+1}-s_i)\ge a'$ for every ordered site configuration, with $\sum_{j-i=j_0}w_{ij}\le2$ at each positive lag $j_0$. Here $a'<2$, $\Gamma=\sum_i g_i$, and $c=(3-\|p\|^2-D(p)-2\pi\Gamma)/(2-a')>0$; the certificate output is $2/c$.

Write $L=1/2$, $I=[-L,L]$, $t=\pi^2/72$, $d=6t$, $k=113/50$, $\rho=2/k^2$, $B_0=1/2+\cot(k/2)/k$, $a=(1-d)/6$, $\theta=a/(\rho-B_0/3+a)$ and $r=t+\theta(B_0/3-t)$. Set $A=\theta\rho$, $b=(1-\theta)t$, $\gamma=2(1-\theta)$, $\omega=\pi/d$ and $B(x)=k\cos(kx)/(2\sin(k/2))$.

For $c>d$ the S20 inequality says $F(1-c-r)\ge E(p)$, where $F=3-\|p\|^2\in(0,2]$ for admissible $p$ and
$$
E(p)= A\langle v,(1-k^2N^{-1})v\rangle+
 b\langle Up,(1-\omega^2K)Up\rangle+\gamma\langle p,Rp\rangle,
\quad v=p-B,\quad
Rp(x)=\int_I(|x-y|-d)_+p(y)\,dy.
$$
Here $N$ is the Neumann Laplacian on *all* real mean-zero functions on $I$, and $K$ the inverse negative second derivative with antiperiodic boundary data on $[-d/2,d/2]$. $Up(x)=\sum_{n\in\mathbb Z}(-1)^np(x+nd)$ after zero extension. For nonsymmetric real $p$, its positive-odd squared Fourier coefficients are cosine squared **plus** sine squared. Parseval for this real signed fold accounts for both. Indeed the normalized coefficient of $Up$ at an odd $j$ is $d^{-1/2}\int_I p(x)e^{-ij\pi x/d}\,dx$: shifts by $nd$ contribute $(-1)^{jn}$, canceling the fold sign. Pairing $j$ and $-j$ recovers the S20 coefficient $(2b/d)(1-j^{-2})q(j\pi/d)$. The $j=\pm1$ spectral coefficients have zero weight, all others are nonnegative.

For $d>1/2$ at most one exterior wing contributes at any $x$, so $\sup_x\int (|x-y|-d)_+dy=(1-d)^2/2$. Symmetry and the Schur test give the same upper bound for $\|R\|_{2\to2}$; pointwise nonnegativity of the kernel alone would not imply it is positive semidefinite. In fact $u(x)=\operatorname{sgn}x$ is a mean-zero unit vector and $\langle u,Ru\rangle=-(1-d)^3/3<0$: the kernel is supported on two opposite-sign triangles and its integral is $2\int_d^1(s-d)(1-s)\,ds$. The norm estimate, rather than a positivity assertion, is essential. The first nonconstant Neumann eigenvalue is $\pi^2$. Consequently the quadratic part of $E$ on arbitrary real mean-zero perturbations dominates
$$
 \left[\theta(\rho-2/\pi^2)-\gamma(1-d)^2/2\right]\|v\|^2>0.00375\|v\|^2.
$$
The continuous quadratic on the closed affine mass-one $L^2$ space therefore has one minimizer. Reflection commutes with every term (including the antiperiodic fold), so uniqueness makes it even. We relaxed positivity, the norm budget and all original affine-window feasibility conditions. The minimum $T_{\rm pair}$ of this relaxation is nevertheless a universal lower bound for $E$ at admissible inputs. No claim of admissibility or certificate optimality is needed.

# Three unknowns suffice even with the pair cost

Write the even Euler equation as
$$
 A(p-B-k^2w)+bU^*(Up-\omega^2 z)+\gamma Rp=\Lambda,\qquad
 -w''=p-B,\quad -z''=Up.
$$
Choose $w'(0)=w'(L)=0$, $w(L)=0$; the Neumann potential's constant changes only the multiplier. Even antiperiodicity gives $z'(0)=0,\ z(d/2)=0$. Write $h=d-L$. For $x\le h$ on the positive half-interval, $Rp(x)=0$. For $h\le x\le L$, reflection of the opposite wing and twice integrating by parts give exactly
$$
 Rp(x)=\int_{d-x}^{L}(y-d+x)p(y)\,dy=J(d-x)-w(d-x),\qquad
 J(s)=\frac{L-s}{2}+\frac{B(L)-B(s)}{k^2}.
$$
Indeed $B''=-k^2B$, $B'(L)=-k^2/2$, and the $w$ contribution is $-w(d-x)$ because both endpoint terms at $L$ vanish. This observation eliminates a second nonlocal integral operator without introducing another unknown boundary value.

On the central interval $0<x<h$ set $P=p(x)$ and initialize the free $w(0),z(0),\Lambda$. As in S22,
$$
 (A+b)P=A(B+k^2w)+b\omega^2z+\Lambda,\quad w''=B-P,\quad z''=-P .
$$
On $h<x<d/2$ put $P=p(x)$, $Q=p(d-x)$, $V=w(d-x)$, $H=B(d-x)$, $R_1=J(d-x)-V$, $R_2=J(x)-w$. The two Euler equations have opposite spectral adjoint signs but the *same* sign on the physical spread costs. Hence
$$
 P+Q=B+H+k^2(w+V)+[2\Lambda-\gamma(R_1+R_2)]/A,
$$
$$
 P-Q=\frac{A[B-H+k^2(w-V)]+2b\omega^2z-\gamma(R_1-R_2)}{A+2b}.
$$
Propagate $w''=B-P,\ V''=H-Q,\ z''=-(P-Q)$ carrying $w,w',z,z'$ from the center and $V(h)=V'(h)=0$ from the physical endpoint. At $d/2$ impose $w=V,\ w'=-V',\ z=0$. These conditions glue the $H^2$ potentials, impose the Neumann mass constraint by integration and make the antiperiodic inverse well defined. No continuity of the densities at $h$ is imposed. The extremal Euler equation and the glued transmission system imply each other, and strict convexity gives sufficiency.

The optimum is again precisely the constant $\Lambda$ in this endpoint gauge. Let $\mathcal H=bU^*(1-\omega^2K)U+\gamma R$. Pair the Euler equation with the zero-mean $v$; it gives $E(p)=\langle B,\mathcal H p\rangle$ at the minimizer. Pair instead with $B$ of mass one and use $\int B(v-k^2w)=0$ by twice integrating by parts with $w=w'=0$ at the two physical endpoints. This proves $E(p)=\Lambda$ without presuming $R$ positive semidefinite. In the $c>d$ branch, $F\le2$ and $T_{\rm pair}>0$ imply the stated output floor. The interval evaluation verifies $d<1-r-T_{\rm pair}/2$, so $c\le d$ also obeys it.

# Reproduction and limits

The directed checker propagates the linear systems using rational enclosures for the constants and outward Taylor bounds. On the overlap, augment the known forcing by $M=J(d-x)$ and $N_0=J(x)$, so $M'=1/2-H'/k^2$ and $N_0'=-1/2-B'/k^2$. For a homogeneous response all fixed forcing terms, including both $1/2$ derivatives, vanish. At $h$, $M=0$ and $N_0=(1-d)/2+[B(L)-B(h)]/k^2$. We use the four responses (three homogeneous plus the forcing), the same three terminal residuals as in S22, and Cramer's rule. The determinant lies between 2.15184597780 and 2.15184597783. Each degree-110 exponential truncation has a per-coordinate outward remainder bounded by $10^{-33}$, before the accounted interval rounding.

A separate Galerkin replay integrates the original positive-part kernel over both opposite-sign triangles with moving limits split at the polynomial cell boundaries. It does not use $J$, the multiplier, the reflected potential identity or the shooting determinant. Fourteen mass-constrained solves, with two quadrature orders and seven approximation degrees, agree at final degree with the certified value to within $10^{-13}$. These numerical cross-checks are not the enclosure proof.

Next: retain the varying denominator $F=3-\|p\|^2$ rather than its upper bound 2. The original affine-window feasibility constraints remain separate.

The original S14 admissibility and S20 physical-space inequality were checked against the prior manuscripts; both verification programs were replayed on the frozen inputs. AI-assisted research draft; no external peer review.
