---
title: "Sharp small-deficit laws for true-mean stability and folded overlap"
date: "1 January 2027"
geometry: margin=0.85in
---

# Statement

Let $b$ range over nonnegative $L^2$ probability densities supported in a unit interval. Extend by zero and recenter so its mean is zero, without otherwise changing its physical support. Let $t=\pi^2/72$, $d=6t$, $I_0=[-d/2,d/2]$, and $b_0(x)=(\pi/(2d))\cos(\pi x/d)$ on $I_0$ and zero otherwise. For $g=b-b_0$, put $n=\|g\|_2$, $G(x)=\int_{-\infty}^x g$, $M=\int\operatorname{dist}(x,I_0)b(x)\,dx$, $R=\int b(x)b(x+d)\,dx$ and
$$E=\iint |x-y|b(x)b(y)\,dx\,dy-t\left(3-\int b^2\right).$$
Then the sharp unrestricted small-deficit laws are
$$
\lim_{\epsilon\downarrow0}\inf_{0<E\le\epsilon}\frac{E}{n^2}=\frac{3t}{4},\qquad
\lim_{\epsilon\downarrow0}\sup_{0<E\le\epsilon}\frac R E=\frac{1}{2t}.
$$
The extrema in these expressions need not be attained at a common density. These are asymptotic in the deficit, not global estimates with these constants for every density.

# Compactness after true-mean recentering

[S15](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.75) gives the exact identity $E=tn^2-2\|G\|_2^2+2M$, the global bound $E\ge\kappa n^2+2M$ for some absolute $\kappa>0$, and $R\le M/t+\tfrac12 n^2$. Thus as $E_j\to0$ we have $n_j\to0$, and positive deficit implies $n_j>0$. The unit interval containing $b_j$ has left endpoint $u_j\in[-1,0]$. On passing to a subsequence $u_j\to u$. Its hull with $I_0$ has length at most $1+d/2<2d$. One may therefore choose a single closed interval $J$ of length strictly less than $2d$ containing all the supports and $I_0$ for all sufficiently large $j$. For example, enlarge the limiting hull slightly at either end. Functions and primitives below are considered on this common interval.

Suppose $E_j/n_j^2$ is bounded. The normalized functions $h_j=g_j/n_j$ have a weakly convergent subsequence in $L^2(J)$, with limit $h$ and $\|h\|_2\le1$. On the exterior of $I_0$ each $h_j$ is nonnegative, and for $\eta>0$ its mass at distance at least $\eta$ from $I_0$ is at most $M_j/(\eta n_j)=O(n_j/\eta)$. Weak convergence against indicators therefore shows $h=0$ a.e. outside $I_0$ (apply the estimate for a sequence $\eta\downarrow0$). The integrals of $h$ and $xh$ vanish. The primitives $H_j=G_j/n_j$ converge strongly in $L^2(J)$ to the primitive $H$ of $h$: their increments are bounded by $|x-y|^{1/2}$ by Cauchy-Schwarz, and weak convergence against interval indicators gives pointwise convergence. Now $H$ vanishes at both ends of $I_0$, and its integral is zero since $h$ has zero first moment. Periodic Wirtinger on $I_0$ gives $2\|H\|_2^2\le (t/4)\|h\|_2^2$.

# Sharp local coercivity

For every sequence whose ratios $E_j/n_j^2$ stay bounded, the identity and the nonnegativity of $M_j$ give
$$\liminf\frac{E_j}{n_j^2}\ge t-2\|H\|_2^2\ge\frac{3t}{4}.$$
If the ratios tend to infinity there is nothing to prove; taking a subsequence realizing the liminf covers oscillation. The positive cosine perturbations in S15, $b=b_0+\delta\cos(2\pi(x+d/2)/d)$ on $I_0$, have $E/n^2=3t/4$ at every sufficiently small $\delta>0$ and $E\to0$. This proves the first assertion.

# Sharp local folded overlap

If $E_j/n_j^2\to\infty$, the bound $R_j\le M_j/t+n_j^2/2$ and $2M_j\le E_j$ directly give $\limsup R_j/E_j\le1/(2t)$. Otherwise take a subsequence with bounded ratios as above. Write $Q(f)=\|f\|_2^2-2\int f(x) f(x+d)\,dx$, extended by zero off $J$. The two shifted end slices are disjoint because $|J|<2d$. Consequently $Q$ is a nonnegative bounded quadratic form: it is the squared difference across each pair of matched slices, plus the squared norm on all remaining points (when $|J|\le d$ it is just the squared norm). It is therefore weakly lower semicontinuous. Since the shifted copies of $b_0$ vanish on $I_0$ and are at most $\operatorname{dist}(x,I_0)/t$ outside, expansion of $R$ gives
$$E_j-2tR_j\ge tQ(g_j)-2\|G_j\|_2^2.$$
The weak limit $h$ is supported on $I_0$, whose translate by $d$ meets it only at its endpoint. Thus $Q(h)=\|h\|_2^2$ and
$$\liminf\frac{E_j-2tR_j}{n_j^2}\ge tQ(h)-2\|H\|_2^2\ge (3t/4)\|h\|_2^2\ge0.$$
As $E_j\ge\kappa n_j^2$, division by $E_j$ yields the asserted upper bound in this regime too.

For sharpness, take physical interval $[-1/2,1/2]$. Fix an even bounded smooth probability density $\psi$ supported on $[-d/8,d/8]$. For $s>0$ sufficiently small, define
$$b_s=b_0+\mathbf{1}_{|x+d/2|<s}+\mathbf{1}_{|x-d/2|<s}-4s\psi.$$
The negative part of the perturbation lies where $b_0$ is uniformly positive, and $s<(1-d)/2$ keeps the outer slivers inside the unit interval. Mass and mean are unchanged. The two slivers have total length $4s$, and are disjoint from the correction. Hence $n_s^2=4s+16s^2\|\psi\|_2^2$. Also $M_s=s^2$ and $\|G_s\|_2^2=O(s^2)$ since $\|g_s\|_1=8s$. The two slivers overlap exactly after one shift, giving $\int g_s(x)g_s(x+d)\,dx=2s$; all terms involving $\psi$ in this quadratic vanish for small enough $s$. The linear contribution to $R_s$ lies between zero and $M_s/t$. Therefore $E_s=4ts+O(s^2)$ and $R_s=2s+O(s^2)$, proving that the upper ratio is sharp.

# Scope and verification

This uses the unconditional variational identities of S15, not RH or any information about zeta zeros. Without an explicit rate for these local limits it does not strengthen the numerical finite-deficit certificate floor or any known slope estimate. The two extreme perturbations have different shapes: one stays inside the reference interval and one concentrates equally at its edges. A next question is to quantify the errors in these bounds uniformly. The verifier checks the sliver geometry and positivity of the disjoint-slice quadratic form by exact arithmetic; compactness and sharpness rest on the proof, not sampling.

An independent replay integrated the original distance functional using the cumulative distribution, rather than the deficit identity. Across eight cosine frequencies it recovers the predicted ratios; twelve matched-sliver examples check the separate overlap witness. These numerical checks do not replace the limit arguments.

AI-assisted research draft. External peer review pending.
