---
title: "A quantitative two-lattice margin for nonnegative affine-window certificates"
date: "1 January 2027"
geometry: margin=0.85in
---

# Statement

In the S13 class, every numerical certificate output is at least
$$
\frac{2}{1-\pi^2/72-1/200000}>2.31771957.
$$
This strengthens the strictly positive but nonquantitative two-lattice improvement of S13. It is an obstruction to the selected proof method, not to the underlying zeta slope. The stated margin is deliberately conservative.

Let $b\ge0$ be a unit-mass density on $I=[-1/2,1/2]$, extended by zero, with $A=\int b^2$ and $C=\iint |x-y|b(x)b(y)dxdy$, $A+C<3$. Put $t=\pi^2/72$, $F(x)=\int_{-\infty}^xb$, $q(u)=|\int e^{iux}b(x)dx|^2$. The numerical certificate consists of an inequality $\sum_{i<j}w_{ij}q(u_j-u_i)+\sum_i d_i(u_{i+1}-u_i)\ge a$ for all ordered real sites, with nonnegative weights of total at most two at each positive index lag $h=j-i$ and nonnegative gap charges $d_i$ of total $\Delta$. Require $a<2$ and $c=(3-A-C-2\pi\Delta)/(2-a)>0$; the numerical output is $2/c$.

# Deficit and central quantiles

Write $r=\sqrt t\,b-\sqrt{2F(1-F)}$ and $E=\int r^2=C-t(3-A)$. The identity follows by $C=2\int F(1-F)$ and the substitution $z=F(x)$ in the cross term. At period $d$, the coefficient of index $h$ of $P_db(x)=\sum_k b(x+kd)$ on $[0,d]$ is $d^{-1}\widehat b(2\pi h/d)$ up to conjugation. Hence $2\sum_{h\ge1} q(2\pi h/d)=J_d-1$, where $J_d=d\int_0^d|P_db|^2$. The lag budget bounds the finite pair sum by this full sum on the lattice $u_i=2\pi i/d$. The unit-period lattice and Parseval imply $c\le1-C/(3-A)$. If $E\ge e=1/100000$, this is at most $1-t-e/2$ since $A\ge1$. It remains to treat $E<e$.

Put $\eta=1/1000$, $d=9/10$. The set $I_0=\{\eta<F<1-\eta\}$ is a nonempty interval of length $L$; endpoints where $F$ is flat do not affect the argument. On its interior, integration of
$$
(2\arcsin\sqrt F)'=\sqrt{2/t}+\frac{r}{\sqrt{tF(1-F)}}
$$
gives
$$
L\le \pi\sqrt{t/2}+\sqrt{E/(2\eta(1-\eta))}< 0.894 < d .
$$
Here the angle variation is at most $\pi$, and the Cauchy--Schwarz estimate uses $L\le1$. In particular two points separated by $d$ cannot both belong to $I_0$. This geometry only localizes the central quantiles; it does not truncate $b$.

# Energy of the tails

Let $U=\int_{I\setminus I_0} b^2$. Multiplying the definition of $r$ by $b$ on these tails gives
$$
U\le\frac{4\sqrt2}{3\sqrt t}\eta^{3/2}+\sqrt{E/t}\,\sqrt U .
$$
Indeed, the two tails contribute at most $2\int_0^\eta\sqrt{2z}\,dz$ to the cross term using $b=F'$. For flat parts at the two cut levels $b=0$ a.e.; the substitution is valid even when $F$ is non-strictly increasing. In particular
$$
\sqrt U\le\sqrt{4\sqrt2\,\eta^{3/2}/(3\sqrt t)}+\sqrt{E/t}<0.022.
$$
Put $R(d)=\int b(x)b(x+d)\,dx$. Each nonzero pair contains a tail point, so $R(d)\le2\sqrt{AU}$ by two Cauchy--Schwarz estimates. At the second period $d$, only adjacent copies of $b$ can overlap since $2d>1$. The folded energy is therefore
$$
J_d=d\int_0^d\Big|\sum_{k\in\mathbb Z}b(x+kd)\Big|^2dx=d(A+2R(d)) <0.98 A.
$$
We used $A\ge1$ and $0.9+4(0.9)(0.022)<0.98$.

# Elimination of arbitrary gap charges

The $d$-lattice gives $a\le J_d-1+(2\pi/d)\Delta$. Set $c'=(3-A-C)/(3-J_d)$. Its denominator is positive and
$$
c'\le(1-t)\frac{3-A}{3-J_d}<\frac{1-t}{1.01}<d .
$$
Here $A\ge1$, $3-A\le2$ and $A-J_d>0.02 A$. The inequality for the signed residual is $3-A-C-2\pi\Delta-c'(2-a)\le2\pi(c'/d-1)\Delta\le0$. Thus $c\le c'< (1-t)/1.01 < 1-t-e/2$, which finishes the argument in the small-deficit regime. This second test uses one fixed period for all near-extremizers and does not assume their tails vanish.

# Scope and next comparison

This explicit barrier does not improve the actual RH-conditional upper slope 2.389446297372029, its proven lower bound 2, or the fixed-kernel barrier of S12. A quantitative margin for all admissible outputs is not a formula for the optimum. The cutoff and period could be optimized, and a sharp joint inequality for the periodized autocorrelation energy and CDF deficit is not established here.

[S13](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.73) proves the square identity and the one-lattice bound in this certificate class. [S12](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.72) gives the upper slope under RH. The method result here assumes neither RH nor an arithmetic realization of every permitted certificate. The independent audit included exact periodization versus direct overlap, fractional-cell quantile tails and rational enclosures for the constants. These finite checks are not a substitute for the continuum proof.

AI-assisted research draft, independently replayed and audited. External peer review is pending.
