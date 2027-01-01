---
title: "A positive-generator barrier for all affine windows and its half-cosine extremizer"
date: "1 January 2027"
geometry: margin=0.85in
---

# Which optimization this settles

S12's equally spaced configuration rules out upper slopes near 2 for one fixed Fourier kernel. Could a different nonnegative unit-mass generator remove the obstruction? No, not if the same translated-pair numerator and the same affine allocation of two units per lag are retained. The bound below optimizes the **barrier functional**, not the achieved upper slope. No new bound on the actual zeta slope is claimed.

Let $I=[-1/2,1/2]$. For any real, nonnegative $b\in L^2(I)$ of mass 1, set
$$
 A=\int b^2,\qquad C=\iint |x-y|b(x)b(y)\,dx\,dy,\qquad q(u)=\left|\int b(v)e^{iuv}dv\right|^2 .
$$
Suppose $A+C<3$. Consider any finite window length $m$ with nonnegative pair and gap weights $w_{ij},d_i$, at most two total pair weight at each lag, and an affine inequality $\sum_{i<j} w_{ij}q(u_j-u_i)+\sum_i d_i(u_{i+1}-u_i)\ge a$ for all ordered real sites. Put $\Delta=\sum d_i$, $a<2$, and consider the numerical output $2/c$ for $c=(3-A-C-2\pi\Delta)/(2-a)>0$. These are algebraic requirements only. They do not assert that every $L^2$ generator supports the analytic translated-pair estimate needed for an RH sampling theorem. Restricting to those that do cannot invalidate a barrier for the larger class.

**Theorem (unconditional certificate obstruction).** Every such output satisfies
$$
 \frac2c\ \ge\ R_b:=\frac{2(3-A)}{3-A-C}\ \ge\ \frac{2}{1-\pi^2/72}=2.317706150297308\ldots .
$$
The second inequality is sharp for $R_b$. Its only optimizers are translates within $I$ (up to changes on a null set) of a half-cosine on an interval of length $\ell=\pi^2/12$. The first inequality need not be sharp at that generator: an explicit second lattice there strengthens $2/c$ to at least $2.729175398810767\ldots$.

# Lattice test and an exact variational identity

At sites $u_j=2\pi j$, Parseval on $I$ gives $2\sum_{h\ge1} q(2\pi h)=A-1$. As every lag has total weight at most two, $a\le A-1+2\pi\Delta$. Write $c_1=(3-A-C)/(3-A)$. At these sites the signed residual obeys
$$3-A-C-2\pi\Delta-c_1(2-a)\le 2\pi(c_1-1)\Delta\le0,$$
because $0<c_1<1$. Since $2-a>0$, this yields $c\le c_1$ without dividing by the possibly nonpositive intermediate estimate $3-A-2\pi\Delta$. Here $C>0$ because an absolutely continuous nonzero probability measure cannot be a point mass. In particular $3-A>0$ and all divisions have positive denominators.

Extend $b$ by zero and put $F(x)=\int_{-\infty}^x b(y)dy$. For independent samples $X,Y$ from this density, Tonelli applied to the indicator that exactly one of $X,Y$ is below $x$ gives $C=2\int F(1-F)dx$. For any $t>0$, completion of a square gives the identity
$$
 tA+C-\frac{\pi\sqrt{2t}}4
 =\int_{\mathbb R}\left(\sqrt t\, b(x)-\sqrt{2F(x)(1-F(x))}\right)^2dx .
$$
Indeed, the cross term integrates to $2\sqrt{2t}\int_0^1\sqrt{z(1-z)}dz=\pi\sqrt{2t}/4$ by the absolutely continuous chain rule for a primitive of $\sqrt{z(1-z)}$. Set $t=\pi^2/72$, so the constant equals $3t$. Then $C\ge t(3-A)$, and $R_b=2/(1-C/(3-A))\ge2/(1-t)$.

# Equality; what is and is not sharp

A zero square forces $F'=\sqrt{2/t}\sqrt{F(1-F)}$ almost everywhere. On the connected open transition interval where $0<F<1$, the chain rule on compact subintervals gives $(2\arcsin\sqrt F)'=\sqrt{2/t}$. Hence, for its left endpoint $a_0$,
$$
 F(x)=\frac{1-\cos(\pi(x-a_0)/\ell)}{2},\qquad
 b(x)=\frac{\pi}{2\ell}\sin\left(\frac{\pi(x-a_0)}{\ell}\right),
 \qquad \ell=\pi\sqrt{t/2}=\pi^2/12.
$$
Outside the interval $F$ equals 0 or 1. This half-sine is the centred half-cosine translated by $a_0+\ell/2$. Conversely it attains equality. Its exact integrals are $A=\pi^2/(8\ell)=3/2$, $C=\ell/4=\pi^2/48$, with $A+C<3$ and $\ell<1$.

The optimizer for the first lattice illustrates why sharpness cannot be transferred to the original problem. For any generator contained in an interval of length $d\in(0,1]$, testing sites $2\pi j/d$ and applying Parseval on that interval gives $a\le dA-1+(2\pi/d)\Delta$. Take $c_d=(3-A-C)/(3-dA)$. If $0<c_d\le d$ then
$$
 3-A-C-2\pi\Delta-c_d(2-a)\le2\pi(c_d/d-1)\Delta\le0.
$$
For the optimizer choose $d=\ell$. Then $c_d=0.73282208\ldots<\ell$, and the numerical floor becomes $2/c_d=2.729175398810767\ldots$. This stronger estimate is for that particular generator; it is not uniform over all $b$. Nor does its strictness at the optimizer alone prove a uniform positive improvement over 2.31770615 for the infimum of all certificate outputs.

# Two lattices give a strict uniform gap

In fact the first-lattice floor cannot even be approached by the *outputs* of this full class. There exists an absolute $\delta>0$ such that every admissible output obeys $2/c\ge 2/(1-\pi^2/72)+\delta$. This is an existence result for a method gap, without an effective value for $\delta$.

Otherwise take a sequence of generators, windows and charges with outputs tending to $2/(1-t)$, where $t=\pi^2/72$. Squeezing by the first lattice gives $C_n/(3-A_n)\to t$. Since $0<3-A_n\le 3$, the square identity gives $\|\sqrt t\,b_n-\sqrt{2F_n(1-F_n)}\|_2\to0$. On $I$, the distribution functions are uniformly $1/2$-Hölder with constant at most $\sqrt3$, by Cauchy--Schwarz and $A_n<3$. They have fixed endpoint values 0 and 1. Arzelà--Ascoli yields a uniformly converging subsequence $F_n\to F$. Uniform continuity of $z\mapsto\sqrt{2z(1-z)}$ on $[0,1]$ makes $b_n$ converge strongly in $L^2(I)$ to $b=\sqrt{2F(1-F)/t}$. The integral of the limit density is $F$ because of convergence in $L^1(I)$. Hence the limiting generator is one of the compact half-cosines, by the equality classification. In particular $A_n\to3/2$, and $C_n\to \ell/4$ by its CDF formula. No near-extremizer is assumed to vanish identically off a short interval.

Now fix the *same* period $d=\ell$ throughout this subsequence. On one period, let $P_db(x)=\sum_{k\in\mathbb Z} b(x+kd)$ with the original zero extension. The periodization is a bounded linear map from $L^2(I)$ to $L^2([0,d])$: at almost every point there are at most $1+\lceil1/d\rceil$ nonzero summands and the integrals of their squares sum to $A$. For $J_d(b)=d\int_0^d|P_db|^2$, Parseval gives $2\sum_{h\ge1}q(2\pi h/d)=J_d(b)-1$. Thus, even with overlapping tails, $a_n\le J_d(b_n)-1+(2\pi/d)\Delta_n$. Strong convergence gives $J_d(b_n)\to J_d(b)=dA$: in the limit the support has length exactly $d$, so translates do not overlap except on null sets, regardless of its position in $I$. Consequently
$$
 c'_n=\frac{3-A_n-C_n}{3-J_d(b_n)}\ \longrightarrow\ \frac{3-3/2-\ell/4}{3-3\ell/2}=0.73282208\ldots<d.
$$
For all large $n$, $3-J_d(b_n)>0$ and $0<c'_n<d$, so the second-lattice inequality gives $c_n\le c'_n$. This would force $\liminf 2/c_n\ge2.72917539\ldots>2/(1-t)$, a contradiction. This compactness proof does not identify a usable numerical gap, let alone one of size $2.72917539-2.31770615$. It needs no uniform bound on the number of sites or on the weights beyond the affine capacity and nonnegativity hypotheses.

# Checks and scope

The proof above is analytic and uses no observations about the spacing of actual zeros. An independent exact replay folds rational histograms modulo shorter periods and also sums their shifted overlaps before checking that the two energies agree. It tests the elimination of nonzero gap charges at admissible rational costs. A second arctangent identity, $\pi/4=2\arctan(1/3)+\arctan(1/7)$, independently brackets both constants and verifies the strict inequalities between them. The diagnostics supplement rather than prove the compactness argument. [S12](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.72) supplies the motivating certificate architecture and the previous RH-conditional upper bound on the actual slope, 2.389446297372029; S13 does not change it or the lower bound 2.

# What remains

Obtain an explicit positive two-lattice margin by bounding how the square-identity deficit controls distance up to translation and periodized overlap, or solve the joint variational problem directly. To reach the true slope 2 by these bounds one must leave nonnegative generators with this affine numerator, introduce zero-specific input, or replace the density-to-slope comparison. No assertion about sign-changing generators, actual equally spaced zeros, unrestricted estimates or N-wave flows follows.

AI-assisted research draft, independently replayed and audited; external peer review is pending.
