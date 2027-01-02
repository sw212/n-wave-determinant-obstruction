---
title: "Three-scalar solution of the full odd spectral relaxation"
date: "2 January 2027"
geometry: margin=0.8in
fontsize: 10pt
---

# Result and scope

This determines the full odd spectral relaxation, not the arithmetic slope. With the hypotheses, Neumann Hessian and notation of [S20](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.80) and the fold of [S21](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.81), the complete odd spectral relaxation has a finite constant-coefficient transmission problem. Its minimum is the third component of a $3\times3$ linear system. Directed rational evaluation gives
$$
0.00103059339280824<T_\infty<0.00103059339280826,\qquad
2.36256223721850<2/(1-r-T_\infty/2)<2.36256223721853.
$$
This *settles the optimum of the countable relaxation itself*, not the optimal S14 certificate. Its transformed minimum is a lower bound for all admissible outputs $2/c$; the discarded spread, nonnegative-generator constraint and factor $F$ can matter. No improved actual RH bound.

For clarity put $t=\pi^2/72,\ d=6t,\ k=113/50,\ \rho=2/k^2$, $B_0=1/2+\cot(k/2)/k$, $a=(1-d)/6$, $\theta=a/(\rho-B_0/3+a)$ and $r=t+\theta(B_0/3-t)$. The [S14 class](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.74) uses a real nonnegative unit-mass generator supported on a unit interval, with squared norm and pair-distance sum below three, and one common nonnegative set of pair weights and gap charges for every ordered site configuration, with pair-weight sum per lag at most two. The method inequality of S20 is $F(1-c-r)\ge T_\infty$ when $c>d$, with $0<F\le2$. The complementary branch is checked below. The actual arithmetic lower and RH-conditional upper bounds stay $2$ and $2.389446297372029\ldots$.

## Physical-space quadratic problem
Put $I=[-1/2,1/2]$, $D=[-d/2,d/2]$, $\omega=\pi/d$, $A=\theta\rho$, $b=(1-\theta)t$. The trial density is $p=b_*+v$ where $v$ is even, real, mean zero, in $L^2(I)$, not necessarily preserving positivity. Fold its zero extension by $U p=\sum_n(-1)^np(x+nd)$ on $D$. Let $N$ denote the Neumann Laplacian on even mean-zero functions of $I$, and $K$ the inverse negative second derivative on the antiperiodic circle of length $d$. It is well defined, with eigenvalues $1/(j\omega)^2$ for all odd integers. By S21 Parseval, including $j=1$ whose weight is zero, the exact S20 objective is
$$
\langle v,A(1-k^2N^{-1})v\rangle+b\langle Up,(1-\omega^2 K)Up\rangle_{D}.
$$
Indeed the ordinary positive-odd squared coefficients sum to $d\|Up\|^2/2$; subtracting their $j^{-2}$-weighted sum gives precisely the displayed operator. Both terms are nonnegative, the first is coercive. The unique minimizing density in this affine space obeys
$$
 A(v-k^2w)+bU^*(Up-\omega^2 z)=\Lambda,\quad -w''=v,\quad -z''=Up.
$$
The constant $\Lambda$ accounts for the mass constraint. We may choose $w$ with $w(1/2)=0$ instead of mean zero, changing only $\Lambda$; both Neumann endpoints remain compulsory. Even antiperiodicity gives $z'(0)=0,\ z(d/2)=0$. The adjoint unfolds by signed translations back to $I$, with no distance or multiplicity factor.

## Two ODE intervals
Write $h=d-1/2$, $B(x)=b_*(x)=k\cos(kx)/(2\sin(k/2))$. For $0<x<h$ there is no overlap: $P=p(x)$ and
$$
P=[A(B+k^2 w)+b\omega^2 z+\Lambda]/(A+b),\qquad -w''=P-B,\quad -z''=P.
$$
Initialize $w'(0)=z'(0)=0$. The two unknown initial values and $\Lambda$ give exactly three unknowns. For $h<x<d/2$ put $V=w(d-x), H=B(d-x), P=p(x), D_2=p(d-x)$, so $Up=P-D_2$ and $U^*(Up-\omega^2 z)$ has opposite signs on the two sheets. Sum and difference give
$$
P+D_2=B+H+k^2(w+V)+2\Lambda/A,\qquad
P-D_2=\{A[B-H+k^2(w-V)]+2b\omega^2 z\}/(A+2b).
$$
Here $-w''=P-B$, $-V''=D_2-H$, $-z''=P-D_2$. At $h$ carry $w,z$ and their first derivatives continuously from the central interval, and set $V(h)=V'(h)=0$ by the physical endpoint gauge and Neumann condition. The three residuals at $d/2$ are
$$
 w-V,\qquad w'+V',\qquad z.
$$
Set them to zero. This yields $H^2$ potentials after even and reflected gluing. The density is only piecewise smooth: no continuity condition on $P$ across the moving support edge is warranted. Integration of $-w''=v$ with the two Neumann conditions guarantees $\int v=0$; even antiperiodic extension of $z$ with the mixed endpoint conditions gives the required inverse $K$. Conversely the optimizer supplies the shooting solution by its Euler equation. Uniqueness for the homogeneous problem follows by pairing with $v$ and using strict positivity of the Neumann Hessian, then the gauges; the interval determinant independently excludes zero.

## Read the value from the multiplier
Writing $\mathcal H=bU^*(1-\omega^2K)U$, testing the Euler equation against $v$ shows the minimum equals $\langle B,\mathcal H p\rangle$ because $\int v=0$. Even without imposing mean zero on $w$, the Hessian pairings with $v$ are unchanged. Integration by parts twice, $B''=-k^2B$, and both $w=w'=0$ at the physical endpoints give $\int B(v-k^2w)=0$. As $\int B=1$, the complete minimum is **exactly $\Lambda$**.

## Verification
On each of the two intervals augment the state with $B,B'$ (and $H,H'$ on the overlap) and $\Lambda$ whose derivative is zero. $H'(h)=+k^2/2$ has the reversed-coordinate sign. Propagate each linear response with the exponential of a constant real matrix, using its degree-110 Taylor polynomial with a row-norm, rational outward remainder. For $C$ bounding the scaled matrix infinity norm the remainder per coordinate is at most $\|y_0\|_\infty C^{111}3^{\lceil C\rceil}/111!$, strictly below $10^{-33}$ in the checker. The three homogeneous columns and one source column give the three residual equations; the determinant is approximately $1.96789484282755$. Cramer's rule with the S21 interval primitives gives the quoted strict brackets. It also checks the complementary $c\le d$ branch. An independent replay instead minimizes the original quadratic functional by a constrained piecewise Legendre Galerkin method in the density variable. For both inverses it evaluates the derivative energy by integrating the squared primitive, without shooting, Euler multipliers or a continuity condition on the density. The split unit interval includes the two overlap boundaries. The mass-one constraint is enforced independently; both parity factors and reflected-sheet signs enter the numerical objective. This check is numerical; the rational Taylor calculation certifies the enclosure. The original constraint $b_{\rm generator}\ge0$ was not used here; even proving positivity alone would not demonstrate sharpness for the full certificate class. A further direction is coercivity of the pair-spread correction evaluated near this now determined optimizer.

AI-assisted research draft; external review pending.

