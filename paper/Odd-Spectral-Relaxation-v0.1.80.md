---
title: "The complete odd spectral relaxation of the affine-window bound"
subtitle: "D31-S20 | Exact midpoint-even inverse and a finite certificate"
date: "1 January 2027"
geometry: margin=0.85in
---

# Result and hypotheses

Every nonnegative affine-window certificate in the class of [S14](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.74) returns a number $2/c\ge M_{20}$, where $2.3624662246<M_{20}<2.3624662247$. This strictly improves the explicit [S19](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.79) method floor, not the actual arithmetic lower bound $2$ or the RH-conditional upper bound $2.389446297372029\ldots$ of [S12](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.72). The numerical interval encloses our witness constant, not the unknown optimal certificate output. The countable relaxation below is characterized exactly without asserting that its optimum is attainable by a certificate.

Specifically, $b$ is a real, nonnegative, unit-mass $L^2$ function supported in an interval of length one. Translate its support into $[-1/2,1/2]$. Put $A=\int b^2,\ C=\iint |x-y|b(x)b(y)\,dx\,dy,\ q(s)=|\int b(y)e^{isy}\,dy|^2$. Require $A+C<3$. One set of nonnegative weights $w_{ij},g_i$ on a fixed finite ordered configuration length must satisfy, for all ordered real sites $s_i$,
$$
\sum_{i<j} w_{ij}q(s_j-s_i)+\sum_i g_i(s_{i+1}-s_i)\ge a',\qquad \sum_{j-i=h} w_{ij}\le 2\quad(h\ge1).
$$
Here $a'<2,\ \Gamma=\sum_i g_i$ and $c=(3-A-C-2\pi\Gamma)/(2-a')>0$. Nonnegativity, the common gap charges and lag budget matter for the two-lattice argument; the result does not cover arbitrary sign-changing kernels.

Set $t=\pi^2/72,\ d=6t,\ k=113/50,\ \rho=2/k^2,\ B=1/2+\cot(k/2)/k,\ a=(1-d)/6,\ \theta=a/(\rho-B/3+a),\ r=t+\theta(B/3-t)$. Let $b_*(y)=k\cos(ky)/(2\sin(k/2))$, $h=b-b_*$, $F=3-A$; $0<F\le2$. The [two-lattice calculation and positive antiperiodic deficit of S19](https://github.com/sw212/n-wave-determinant-obstruction/blob/0e881c5fdcb3d198efabd8a1f282f27c0d983364/paper/Eight-Phase-Modes-v0.1.79.md) give, for $c>d$,
$$
F(1-c-r)\ge\theta\left(\rho\|h\|^2-2\left\|\int_{-1/2}^{y}h\right\|^2\right)+(1-\theta)\left[2 S+\frac{2t}{d}\sum_{j=3,5,\dots}(1-j^{-2})q(j\pi/d)\right],
$$
where $S=\iint (|x-y|-d)_+b(x)b(y)\,dx\,dy\ge0$. This proof starts from that inequality, not from assumptions about zeta zeros.

# Exact Neumann inverse
All norms and pairings below are unweighted on the centered unit interval. On the real even, mean-zero subspace let $L=-\partial_y^2$ with Neumann boundary conditions. Its eigenvalues are $(2n\pi)^2$, $n\ge1$. In S19 (2) we may discard the nonnegative midpoint-odd Hessian, but retain the *exact* midpoint-even Hessian operator $A_e=\theta\rho(I-k^2L^{-1})$. It is bounded, self-adjoint and coercive, and
$$
 A_e^{-1}=(\theta\rho)^{-1}[I+k^2(L-k^2)^{-1}].
$$
The equality holds on each eigenfunction and by boundedness on the entire subspace. This retains all even Neumann modes; it requires neither a truncated PDE basis nor a tail estimate for this inverse.

Write $s(z)=2\sin(z/2)/z,\ s(0)=1,\ f_\lambda=\cos(\lambda y)-s(\lambda)$ and $G_{ij}=\langle f_{\lambda_i},f_{\lambda_j}\rangle$ as in S19. For each $\lambda=j\pi/d,\ j\ge3$ odd, solve $(L-k^2)w=f_\lambda$ by inspection:
$$
 w_\lambda(y)=\frac{\cos(\lambda y)-a_\lambda\cos(ky)}{\lambda^2-k^2}+\frac{s(\lambda)}{k^2},\qquad
 a_\lambda=\frac{\lambda\sin(\lambda/2)}{k\sin(k/2)}.
$$
Both endpoint derivatives vanish, the forcing has zero mean, and integrating the equation gives $\int w_\lambda=0$. No resonant denominator is present since $\lambda>k$ and $0<k<2\pi$. Thus, writing $G_{i,k}$ for the centered Gram pairing of frequencies $\lambda_i,k$, the exact dual penalty is the symmetric matrix
$$
 H_{ij}=\langle f_{\lambda_i},A_e^{-1}f_{\lambda_j}\rangle
 =(\theta\rho)^{-1}\left[G_{ij}+k^2\frac{G_{ij}-a_{\lambda_j}G_{i,k}}{\lambda_j^2-k^2}\right].
$$
The entries need no infinite sums. For finite real $u$, S19's square completion in the $A_e$-norm now gives $F(1-c-r)\ge T_e(u):=2u^\top m-u^\top[\operatorname{diag}(\alpha_j^{-1})+H]u$ in the $c>d$ branch. Here $\alpha_j=(1-\theta)(2t/d)(1-j^{-2}),\ m_j=\int b_*\cos(\lambda_j y)$. For $j=3,5,\ldots,33$ in that order use
$$
\begin{aligned}
10^7(u_1,\ldots,u_8)&=(-80865,8026,22226,-28783,20987,-7007,-6072,13482),\\
10^7(u_9,\ldots,u_{16})&=(-13617,7915,210,-6956,9639,-7590,2171,4000),
\end{aligned}
$$
The subscripts on $u$ in this display are positions in the ordered vector, not harmonic numbers. The rational checker proves $0.00096178531487<T_e(u)<0.00096178531488$; by $F\le2$, all certificate outputs are at least $M_{20}=2/(1-r-T_e(u)/2)$, with the displayed decimal enclosure. The checker verifies the needed $d<1-r-T_e(u)/2$, hence the $c\le d$ branch as well.

# Countable relaxation

 Let $V$ be the even mean-zero subspace above and $J=\{3,5,\ldots\}$. Define $(B_0v)_j=\langle v,f_{\lambda_j}\rangle$. It is a bounded map $V\to\ell^2(J)$: extend $v$ by zero from the unit interval to $[-d,d]$ and apply the Fourier-series Bessel inequality there ($2d>1$). The same argument gives $m\in\ell^2$. The positive diagonal operator $D_\alpha=\operatorname{diag}(\alpha_j)$ and its inverse are bounded since $\alpha_j$ is separated from zero. The complete square in this space has operator $Q=D_\alpha^{-1}+B_0A_e^{-1}B_0^*$, which is positive and boundedly invertible. Consequently
$$
 \inf_{v\in V}\{\langle v,A_ev\rangle+\|D_\alpha^{1/2}(m+B_0v)\|^2\}
 =\langle m,Q^{-1}m\rangle=\sup_{u\ {\rm finite}}T_e(u).
$$
Indeed, use the primal minimizer $v=-A_e^{-1}B_0^*Q^{-1}m$ and the dual equalizer $u=Q^{-1}m$; both discarded squares vanish. Finite support is dense in $\ell^2$, so the finite-section suprema increase to this value. This does **not** minimize the nonnegative-generator problem, which also retains pair spread, imaginary modes, original lattice constraints and the factor $F$.

# An a posteriori error bound

 For any finite $u$ carried by $j\le J_0$ (odd), write $p=b_*-A_e^{-1}\sum_j u_jf_{\lambda_j}$. The formula for $w_\lambda$ makes $p$ explicit, real, even and smooth on the closed interval. The error of the dual witness is exactly $\langle m-Qu,Q^{-1}(m-Qu)\rangle$, at most $\alpha_{\max}\|m-Qu\|^2$. At omitted $j>J_0$ the residual is $\int p\cos(\lambda_j y)$; one integration by parts gives $|\int p\cos(\lambda_j y)|\le C_p/\lambda_j$ with $C_p=2|p(1/2)|+\int|p'|$. Comparison of each summand with half the integral of $x^{-2}$ over its preceding interval of length two gives $\sum_{j>J_0,\ j\ \mathrm{odd}}j^{-2}\le1/(2J_0)$. Thus
$$
 0\le \langle m,Q^{-1}m\rangle-T_e(u)
 \le\alpha_{\max}\left(\sum_{j\le J_0,\ j\in J}|(m-Qu)_j|^2+
 \frac{d^2 C_p^2}{2\pi^2J_0}\right).
$$
This tail bound is for the spectral relaxation, not for the original arithmetic problem. It is not asserted sharp. Future work: obtain a practical enclosure of the full relaxed optimum or retain the discarded real-space pair-spread term with a certified positivity argument.


# Verification

The primary verifier encloses trigonometric values by rational Taylor bounds after argument reduction and rounds interval endpoints outwards. A separate numerical replay compares the resolvent with an even Neumann eigenfunction expansion, checks its differential equation and Neumann endpoints, and verifies the finite primal/dual equality. The exact proof of the countable identity uses coercivity and density, not those diagnostics. AI-assisted research draft; external peer review pending.
