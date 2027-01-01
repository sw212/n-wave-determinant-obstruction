---
title: "Theta-kernel interpolation on a fixed set of zeta ordinates"
subtitle: "Real-ordinate leakage under RH and unconditional complex-node jet interpolation"
date: "1 January 2027"
geometry: margin=0.85in
---

# Fixed targets and a one-sided constant

Assume classical RH for observations on the full signed zeta spectrum; $\Gamma$ denotes its distinct ordinates with weights $m_t$. Use $F(t)=\int f(u)e^{itu}du$ with $f\in C^\infty_c([-B,B])$ understood as smooth on the line. Let $D\subset\Gamma$ be a fixed nonempty finite set. For all sufficiently large $B$ there is a linear interpolation operator taking any $v\in\mathbb C^D$ to such a packet with
$$
 F(d)=v_d \quad(d\in D),\qquad
 \sum_{t\notin D}m_t|F(t)|^2
 \le e^{-2\pi e^{2B}+O_D(B)}\sum_{d\in D}m_d|v_d|^2.            \tag{1}
$$
In fact the construction requires no RH for the variant observing only actual real critical-line ordinates, with their actual orders of vanishing. It makes no claim about off-line zeros sampled at their projected imaginary parts without RH. The displayed coefficient is for angular Fourier convention and support half-width $B$. For fixed $D$, define $L_D(B)=\inf E_s/(E_s+E_D)$ over packets with positive total sample energy, where $E_s$ and $E_D$ are the multiplicity-weighted sums outside and inside $D$. Applying (1) with any nonzero target vector gives $\log(1/L_D(B))\ge 2\pi e^{2B}-O_D(B)$, hence $\liminf_{B\to\infty}\log\log(1/L_D(B))/B\ge2$. The numerical constants are achieved bounds, not asserted optimal. Dependence on $D$ includes the first nonzero Taylor coefficient at each targeted zero and is not uniform in height, spacing or cardinality.

# Exact cardinal functions on the full line

Write $s=1/2+it$, $\Xi(t)=s(s-1)\pi^{-s/2}\Gamma(s/2)\zeta(s)/2$ (here $\Gamma(s/2)$ denotes Euler's gamma function). In this normalization $\Xi=\widehat{K}$, with even kernel
$$
 K(u)=\sum_{n\ge1}e^{u/2}(4x_n^2-6x_n)e^{-x_n},\qquad
 x_n=\pi n^2e^{2u}.
$$
For comparison see Rodgers and Tao [1], eqs. (1)–(3), in their notation $\Xi(t)=8H_0(2t)$ and $K(u)=2\Phi(u/2)$. One can verify directly by setting $k(u)=e^{u/2}\sum_{n\ge1}e^{-x_n}$. Gaussian Poisson summation gives $k(-u)=k(u)+(e^{u/2}-e^{-u/2})/2$, so $K=(\partial_u^2-1/4)k$ is even. For $\Re s>1$ two integrations by parts yield $\int_{\mathbb R} K(u)e^{(s-1/2)u}du=s(s-1)\int k(u)e^{(s-1/2)u}du=\xi(s)$ by the Mellin integral and absolute convergence. The boundary terms at the negative end tend to zero since $\Re s>1$. The superexponential decay of $K$ permits entire continuation, giving the asserted transform. For all fixed $j$, the differentiated series on $u\ge1$ has
$$
 |K^{(j)}(u)|\le C_j e^{A_j|u|} e^{-\pi e^{2|u|}},
$$
because each differentiation increases the bounded polynomial degree in $x_n$, and $\sum n^{M}e^{-\pi(n^2-1)e^{2u}}$ stays bounded. Reflection covers negative $u$.

For $d\in D$ let $m=m_d$, and divide $\Xi(t)$ successively by $t-d$, exactly $m$ times. Each step stays the transform of a smooth profile satisfying the same tail estimate (with different constants). Indeed, for a current profile $g$ with $\widehat g(d)=0$, use
$$
 h(u)=-i e^{-idu}\int_{-\infty}^u e^{idv}g(v)\,dv
     =i e^{-idu}\int_u^\infty e^{idv}g(v)\,dv .
$$
A tail integral of $e^{A|v|-\pi e^{2|v|}}$ is bounded by $C_A e^{A|u|-\pi e^{2|u|}}$ at the corresponding end: once $2\pi e^{2|u|}-A\ge1$, the log integrand decreases with outward slope at most $-1$. The two primitives thus control opposite ends. The differential equation $i h'-d h=g$ bounds all derivatives by induction; integration by parts gives $(t-d)\widehat h(t)=\widehat g(t)$, with the removable value by continuity. The zero sum condition remains valid before each successive division by the exact order $m$. Normalize the final profile $h_d$ by $\Xi^{(m)}(d)/m!\ne0$. Its transform $H_d$ is one at $d$ and zero at every other observed ordinate, regardless of other multiplicities.

# Truncating without losing the exponential constant

Choose a smooth cutoff $\chi_B$ equal to one on $[-B+\epsilon,B-\epsilon]$, zero for $|u|\ge B$, with $j$th derivative bounded by $C_j\epsilon^{-j}$ for $j=0,1,2$; take $\epsilon=e^{-2B}$. By the tail bound and product rule,
$$
 \|(1-\chi_B)h_d\|_1+\|\partial_u^2((1-\chi_B)h_d)\|_1
 \le \exp\{-\pi e^{2B}+O_D(B)\}.
$$
In detail, apply the half-line integral estimate starting at $B-\epsilon$, and note $\epsilon^{-2}=e^{4B}$ and $e^{2(B-\epsilon)}\ge e^{2B}-2$; these costs do not change the leading constant. Hence the error $R_d=\widehat{\chi_B h_d}-H_d$ is bounded by $C(1+t^2)^{-1}\exp\{-\pi e^{2B}+O_D(B)\}$ on the line, using direct integration and two integrations by parts. The zero count $N(T)\ll T\log(e+T)$ implies $\sum_t m_t(1+t^2)^{-2}<\infty$, so this is also an $O(\exp\{-\pi e^{2B}+O_D(B)\})$ bound in the full weighted sample $\ell^2$ norm.

Let $T_B$ synthesize linear combinations of those truncated cardinal functions, viewed as a map from the weighted $\ell^2(D,m)$ into $\ell^2(\Gamma,m)$, and let $J$ be insertion by zero extension. Finite dimensional Cauchy--Schwarz gives $\|T_B-J\|\le\exp\{-\pi e^{2B}+O_D(B)\}=\eta$. Write $P$ for target restriction; then $P J=I$ and $\|P\|=1$. For $\eta<1/2$, $PT_B$ is invertible with inverse norm $\le2$. Thus $T_B(PT_B)^{-1}$ realizes the exact target vector and its survivor norm is $\le2\eta\|v\|$, since the survivor restriction kills $J$. Squaring proves (1).

# Extension: actual complex zero coordinates and prescribed target jets

There is a second, *unconditional*, sampling statement, but it does not use projected real ordinates. For every distinct nontrivial zero $\rho=\beta+i\gamma$ set
$$
 z_\rho=(\rho-\tfrac12)/i=\gamma+i(\tfrac12-\beta),\qquad
 \Lambda=\{z_\rho\},\qquad m_z=\operatorname{ord}_{t=z}\Xi(t).
$$
Thus $|\operatorname{Im}z|<1/2$. Distinct zeros with the same imaginary part can give different complex sample points. The exponential kernel $e^{izu}$, not $e^{i\gamma u}$, is observed. Let $D\subset\Lambda$ be finite and nonempty. Fix integers $j_d\ge0$. For jet data $v=(v_{d,k})_{d\in D,0\le k\le j_d}$ use the norm
$$
 \|v\|_{D,j}^2=\sum_{d\in D}m_d\sum_{k=0}^{j_d}|v_{d,k}|^2 .
$$
For all sufficiently large $B$ there is a linear choice of $f\in C^\infty(\mathbb R)$ supported in $[-B,B]$ such that
$$
 \frac{F^{(k)}(d)}{k!}=v_{d,k}\quad(d\in D,\ 0\le k\le j_d),\qquad
 \sum_{z\in\Lambda\setminus D}m_z|F(z)|^2
 \le \exp\{-2\pi e^{2B}+O_{D,j}(B)\}\,\|v\|_{D,j}^2 .          \tag{2}
$$
The bound concerns **values** at surviving nodes; it does not bound their derivatives. For $j_d=0$ and under RH this is precisely (1); without RH it is a distinct observation model.

**Removing all target zeros.** Put $G(t)=\Xi(t)/\prod_{d\in D}(t-d)^{m_d}$. It is entire and $G(d)\ne0$ for every target. Perform the divisions one after the other. Before each division at $d$ the remaining transform vanishes there; cancellation in the two-sided formula therefore holds at the actual complex value $d$. For $b=|\operatorname{Im}d|$, the right tail of the primitive has absolute value bounded by $e^{b|u|}\int_u^\infty e^{b|v|}|g(v)|\,dv$, and on the left use the other primitive with the analogous bound. These factors increase $A$ in the tail bound by at most $2b$ per division (up to constants); they do not change $\pi$. The differential equation controls all derivatives. Entire Fourier transforms then give the quotient at every complex argument, including the removable value.

**Full-line jet basis.** For each desired Taylor polynomial $V_d(t)=\sum_{k=0}^{j_d}v_{d,k}(t-d)^k$, invert the Taylor series of $G$ at $d$ modulo $(t-d)^{j_d+1}$; its constant term is nonzero. The Chinese remainder theorem for pairwise coprime powers of distinct linear factors gives the unique polynomial $P_v$ of degree less than $\sum_d(j_d+1)$ satisfying
$$
 P_v(t)\equiv V_d(t)/G(t)\pmod{(t-d)^{j_d+1}}\quad(d\in D).
$$
The map $v\mapsto P_v$ is linear. Therefore $P_vG$ realizes all divided-derivative jets and vanishes at all surviving nodes. Multiplication by $t^\ell$ corresponds to $(i\partial_u)^\ell$ on the inverse profile. Each of the finitely many jet basis profiles thus has the same tail bound for every fixed derivative order.

**Strip error and exact correction.** Write $g$ for a basis profile, $E=(1-\chi_B)g$, and $z=x+iy$, $|y|\le1/2$. The Fourier error at $z$ is the real-frequency transform at $x$ of $e^{-yu}E(u)$ up to sign. Its $k$th divided derivative at $z$ uses the multiplier $(iu)^k/k!$. For any fixed $k$, the $L^1$ norms of
$$
 Q_{y,k}(u)=e^{-yu}(iu)^k E(u)/k!\quad\hbox{and}\quad
 \partial_u^2 Q_{y,k}(u)
$$
are bounded by $\exp\{-\pi e^{2B}+O_{D,j,k}(B)\}$ uniformly on the closed strip: the product rule costs at most $e^{|u|/2}$ times a polynomial in $|u|$ and constants in derivatives of the weight, and at most $O(e^{4B})$ for cutoff derivatives. Two integrations by parts in $e^{ixu}$ therefore give the above error divided by $1+x^2$, up to an absolute constant. The classical Riemann--von Mangoldt count with multiplicities yields $\sum_{z\in\Lambda}m_z(1+(\operatorname{Re}z)^2)^{-2}<\infty$ without RH. These estimates apply simultaneously to all target jets and all survivor values. Into the Hilbert space consisting of the weighted target jets and the weighted $\ell^2$ survivor values, the uncut basis realizes $(I,0)$ and the cut basis differs by at most $\eta=\exp\{-\pi e^{2B}+O_{D,j}(B)\}$ in operator norm (the domain is fixed and finite dimensional). Its target block therefore has inverse norm at most $2$ for large $B$. Correct the coefficients with this inverse; the target jets become exact and the survivor norm is at most $2\eta\|v\|_{D,j}$. Squaring proves (2).

# Interpretation

The full-line transform $\Xi(t)/(t-d)^{m_d}$ itself is not a finite-band packet. The smooth cutoff creates nonzero leakage; the true sampling floor at finite bandwidth is not contradicted. For fixed nonempty $D$, (1) supplies the slope 2 from below in the double logarithm, while a translated-window upper bound [3] supplies only an unspecified absolute slope. The matching upper constant or a different asymptotic remains open.

# References

1. B. Rodgers and T. Tao, [*The de Bruijn–Newman constant is non-negative*](https://arxiv.org/abs/1801.05914), eqs. (1)–(3); the theta kernel and normalization, not the finite-support interpolation estimate.
2. [Fixed-bandwidth scalar zeta leakage and multiplicity conventions](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.66).
3. [Joint bandwidth and erasure bounds, including the translated-window converse](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.67).

The finite checks included with this AI-audited research draft illustrate the identities. They are not a proof of RH, a sharp asymptotic, or an external peer review.
