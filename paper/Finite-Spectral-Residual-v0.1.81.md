---
title: "A finite residual identity for the full odd spectral relaxation"
subtitle: "D31-S21 | Two-sided enclosure of the relaxed optimum"
date: "1 January 2027"
geometry: margin=0.85in
---

# Result and scope

In [S20](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.80) write $T_\infty=\langle m,Q^{-1}m\rangle$ for the odd spectral relaxation and let $u$ be its published 16-mode rational witness (not the unknown optimal dual vector). We derive a sum-free expression for $\|m-Qu\|_{\ell^2}^2$ for *any* finitely supported real vector. It gives the following strict two-sided enclosure of the full relaxation, not just of one finite section:
$$
0.00100855013021<T_\infty<0.00121181565108 .
$$
The corresponding *method floor* improves to the explicit number $M_{21}=2/(1-r-(T_e(u)+\|m-Qu\|^2/Q_{\max})/2)$ in $(2.36253147789,2.36253147790)$. Hence $2/c\ge M_{21}$ for every S14 certificate. The upper endpoint for $T_\infty$ is not an upper bound on the optimal value of $2/c$ for the original affine-window problem, let alone on the arithmetic slope. The actual S12 arithmetic bounds are unchanged.

Here the [S14](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.74) generator is real, nonnegative, of unit mass, supported in an interval of length one. With $A=\int b^2,\ C=\iint|x-y|b(x)b(y)$ and $A+C<3$, the coefficient $c=(3-A-C-2\pi\Gamma)/(2-a')$ is positive; $a'<2$. One fixed set of nonnegative lag weights (sum per lag at most two) and gap charges of total $\Gamma$ must satisfy the affine inequality for every ordered site configuration of the prescribed length. For this class [S20's proof](https://github.com/sw212/n-wave-determinant-obstruction/blob/982b5083a8a926ad1680e01bb1a5d004a8a27751/paper/Odd-Spectral-Relaxation-v0.1.80.md) yields $F(1-c-r)\ge T_\infty$ when $c>d$, with $0<F=3-A\le2$. Explicitly $t=\pi^2/72,\ d=6t,\ k=113/50,\ \rho=2/k^2,\ B=1/2+\cot(k/2)/k,\ a=(1-d)/6,\ \theta=a/(\rho-B/3+a),\ r=t+\theta(B/3-t)$. S20 specifies the witness and Neumann inverse; the primary checker includes both. These method results do not improve the arithmetic slope bounds $2$ and $2.389446297372029\ldots$ (upper bound conditional on RH).

# Folding the residual

Put $p=b_*-A_e^{-1}B_0^*u$, extended by zero off $I=[-1/2,1/2]$. It is a real even trigonometric polynomial *on* $I$. If $p_j=\int_I p(x)\cos(j\pi x/d)\,dx$, then $(m-Qu)_j=p_j-u_j/\alpha_j$ for $j=3,5,\dots$: $A_e^{-1}B_0^*u$ has mean zero, so that the mean subtraction on this term has no effect. Set
$$
E=\int_I p^2,\quad O=\int_{\mathbb R}p(x)p(x+d)\,dx .
$$
For $x\in[0,d]$ fold $p$ antiperiodically: $g(x)=\sum_{n\in\mathbb Z}(-1)^np(x+nd)$. The exponentials $d^{-1/2}e^{ij\pi x/d}$ with all odd integer $j$ are an orthonormal basis there (multiply the standard basis by $e^{i\pi x/d}$). Their unnormalized coefficients equal $\int_{\mathbb R}p(x)e^{-ij\pi x/d}dx=p_{|j|}$, since $p$ is even. By Parseval and $2d>1$,
$$
2\sum_{j=1,3,\dots}p_j^2=d\int_0^d g^2=d(E-2O).
$$
Only adjacent translates overlap, and each signed pair contributes $-2p(x)p(x+d)$. Consequently the *exact entire residual norm* is
$$
R^2=\frac d2(E-2O)-p_1^2+\sum_{j\in\operatorname{supp}u}[(u_j/\alpha_j)^2-2(u_j/\alpha_j)p_j].
$$
There is no truncated Fourier tail in this formula.

# Finite evaluation

For transparent finite evaluation, $p(x)=\sum_{\nu}c_\nu\cos(\nu x)$ for $\nu=k$ and the selected $\lambda_j=j\pi/d$. Substitution in the S20 inverse cancels the constant terms, giving
$$
 c_{\lambda_j}=-\frac{u_j\lambda_j^2}{\theta\rho(\lambda_j^2-k^2)},\qquad
 c_k=\frac{k}{2\sin(k/2)}+\sum_j \frac{u_j k^2 a_{\lambda_j}}{\theta\rho(\lambda_j^2-k^2)}.
$$
Write $s(z)=2\sin(z/2)/z$ with $s(0)=1$. Unit-interval uncentered Gram entries and $p_j$ use $[s(\lambda-\mu)+s(\lambda+\mu)]/2$. For the shifted Gram entry in $O$, integrate on $[-1/2,1/2-d]$ using the centered coordinate $x+d/2$, and write $\ell=1-d$. The entry equals
$$
 \frac{\ell}{2}\left[s(\ell(\lambda-\mu))\cos((\lambda+\mu)d/2)+s(\ell(\lambda+\mu))\cos((\lambda-\mu)d/2)\right].
$$
The checker uses directed rational intervals, separately treating diagonal zero frequencies, to get $0.00089297915912<R^2<0.00089297915913$.

# Two operator bounds

Finally $\|B_0\|^2\le d$ by the orthogonality of normalized cosines on $[-d,d]$ after zero extension (the input has zero mean). Put $\alpha_{\max}=(1-\theta)2t/d$ and $Q_{\max}=1/\alpha_3+d/[\theta\rho(1-k^2/(4\pi^2))]$. Thus $I/\alpha_{\max}\preceq Q\preceq Q_{\max}I$, so the exact S20 residual identity sandwiches $T_\infty$ between $T_e(u)+R^2/Q_{\max}$ and $T_e(u)+\alpha_{\max}R^2$. No positivity of the relaxed minimizer need be assumed. The checker verifies the quoted strict outward rounded enclosures and $d<1-r-(T_e(u)+R^2/Q_{\max})/2$ for the complementary S19 branch. The transformed upper endpoint of the spectral relaxation is below $2.36281514638$, and this only limits how much a proof using *this relaxation and $F\le2$* can achieve. It does not impose a new upper bound on $2/c$. Future work could sharpen the enclosure via an explicitly preconditioned dual step, or bound terms of the true nonnegative problem not present in the relaxation.

# Independent replay

The diagnostic verifier integrates the compactly supported profile and its shifted copy directly. It splits the folded interval at every support boundary, computes low cosine coefficients by quadrature and compares against large direct Fourier sums. It also checks the residual identity on additional nonsymmetric-in-index witness vectors. These tests are separate from the directed rational proof; the finite formula, not a truncation, certifies the numerical enclosure. AI-assisted research draft, external review pending.

