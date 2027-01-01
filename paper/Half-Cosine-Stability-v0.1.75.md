---
title: "Mean-matched stability of the half-cosine and linear control of folded overlap"
date: "1 January 2027"
geometry: margin=0.85in
---

# Global stability identity

Let $t=\pi^2/72$, $\ell=6t$, and let $b\ge0$ be a probability density in $L^2(I)$ on a unit interval $I$. Extend it by zero to the line. Set $A=\int b^2$, $C=\iint |x-y|b(x)b(y)\,dx\,dy$, and $E=C-t(3-A)$. The one-lattice variational bound of [S13](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.73) is $E\ge0$. We show that the deficit controls the squared distance to a specific translate of the unique optimizer, not merely the distance to its orbit.

Let $m=\int x b(x)dx$, $a=m-\ell/2$, and $I_0=[a,a+\ell]$. Put
$$
 b_0(x)=\frac{\pi}{2\ell}\sin\!\left(\frac{\pi(x-a)}{\ell}\right)\mathbf{1}_{I_0}(x),\quad
 g=b-b_0,\quad G(x)=\int_{-\infty}^x g(y)dy,\quad M=\int\operatorname{dist}(x,I_0)b(x)dx .
$$
The reference translate is defined on the line: it is not assumed to be supported inside $I$. Write $L$ for the length of the convex hull of $I\cup I_0$. Then
$$
 E=t\|g\|_2^2-2\|G\|_2^2+2M\ \ge\ 
 \left(t-\frac{L^2}{2\pi^2}\right)\|g\|_2^2+2M\ \ge\ \kappa\|g\|_2^2+2M,
 \quad \kappa=t-\frac{(1+\ell/2)^2}{2\pi^2}>0.03618 .
$$
Indeed, the potential $\Phi(x)=tb_0(x)+\int|x-y|b_0(y)dy$ is constant on $I_0$: its second derivative in the interior is $tb_0''+2b_0=0$ since $t\pi^2/\ell^2=2$, and its first derivative at $m$ is zero by symmetry. Outside the interval its derivative is $\pm1$, and it is continuous at the endpoints. Thus $\Phi$ equals its constant value plus $\operatorname{dist}(x,I_0)$. Expanding both quadratics around $b_0$ gives linear term $2\int\Phi g=2M$ and no constant, since $E(b_0)=0$. Write $V(x)=\int |x-y|g(y)dy$. Zero mass gives $V'=2G$; integration by parts gives $\int gV=-2\int G^2$, proving the identity.

The means of $b$ and $b_0$ agree, so $\int G=-\int xg=0$. Also $G$ is zero at both endpoints of the convex hull, by zero mass. Its periodic extension has square-integrable derivative, so the first nonzero Fourier frequency gives $\|G\|_2^2\le(L/(2\pi))^2\|g\|_2^2$. The period need not be the physical support of either density. Because $m\in I$ and $\ell<1$, $L\le1+\ell/2$. This proves the claimed uniform coefficient.

# A sharp fixed-interval constant

If $b$ is supported in its mean-centred interval $I_0$, take the interval of the primitive itself to have length $\ell$. Then $M=0$ and the coefficient improves to $t-\ell^2/(2\pi^2)=3t/4$, sharply. For $x\in I_0$, take
$$b(x)=b_0(x)+\varepsilon\cos(2\pi(x-a)/\ell)$$
and zero otherwise. The perturbation has zero mass and first moment. Its negative part is supported on the middle half, where $b_0$ is bounded below, so sufficiently small $\varepsilon>0$ preserves nonnegativity. The primitive of the perturbation is exactly a multiple of the first periodic sine. The bound is an equality for these densities. No global sharpness of $\kappa$ is claimed.

# Overlap at the preferred period

Put $d=\ell$. In $R(d)=\int b(x)b(x+d)dx$, the term from $b_0$ alone vanishes. The linear part is $\int g(x)[b_0(x+d)+b_0(x-d)]dx$. Its coefficient vanishes a.e. on $I_0$; outside, at most one shifted density is nonzero and $\sin z\le z$ gives a bound $\operatorname{dist}(x,I_0)/t$, since $\pi^2/(2\ell^2)=1/t$. Thus the linear part is at most $M/t$. For the quadratic part, the two end slices of the hull entering the integral lie in disjoint intervals up to null sets because $L\le1+d/2<2d$. Applying $2|vw|\le v^2+w^2$ yields
$$
 R(d)\le M/t+\tfrac12\|g\|_2^2\le E/(2\kappa).
$$
A generic continuity bound in $L^2$ only gives square-root loss. The linear estimate uses both the slope at the edge and the nonnegative exterior density.

# A stronger numerical consequence

Use exactly the class of certificates defined in [S14](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.74): $A+C<3$, nonnegative pair weights of total at most two per positive index lag, nonnegative gap charges of total $\Delta$, affine lower constant $a'<2$ for all ordered sites, and $c=(3-A-C-2\pi\Delta)/(2-a')>0$. If $E\ge1/300$, the unit lattice gives $c\le1-t-E/(3-A)\le1-t-1/600$. Otherwise at period $d$, the folded energy is
$$J_d=d(A+2R(d))\le d(A+1/(300\kappa)).$$
Therefore
$$
 \frac{3-J_d}{3-A}\ge1+\frac{(1-d)-d/(300\kappa)}{2},\qquad
 c'=\frac{3-A-C}{3-J_d}\le\frac{1-t}{1+[(1-d)-d/(300\kappa)]/2}<0.822<d .
$$
Here $A\ge1$, $0<3-A\le2$, and the numerator of the correction in the denominator is positive. As $a'\le J_d-1+(2\pi/d)\Delta$, subtract $c'(2-a')$ from the numerator defining $c$ to obtain at most $2\pi(c'/d-1)\Delta\le0$. Hence $c\le c'<1-t-1/600$. Combining regimes gives
$$\frac2c\ge\frac{2}{1-\pi^2/72-1/600}=2.322191281142700839\ldots .$$

This does not change the actual [RH-conditional zeta slope bounds](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.72) or identify the optimal method output. A sharp universal stability coefficient without the support restriction, or a sharper bound on the joint overlap and defect, is not established.

# Verification and provenance

The original rational replay checks 3,125 signed interactions and 9,375 disjoint-slice inequalities. An independently written verifier translates 324 pairs of probability histograms on nonuniform partitions to equal means, then recovers the interaction in two ways: by integrating the distance kernel over every cell pair and by integrating the squared primitive at all breakpoints. It computes 972 signed folds by cutting cells at the new period and comparing direct periodization with shifted overlap. Independent rational arctangent intervals enclose the method floor strictly between 2.32219128114270083 and 2.32219128114270085. These finite checks test identities and constants; the arguments above establish the continuum statements.

AI-assisted research draft. External peer review pending.
