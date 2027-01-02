---
title: "Which lattice periods change the one-charge optimum?"
subtitle: "S32 and S33: individual exclusions and joint redundancy at the same base"
date: "2 January 2027"
geometry: margin=0.85in
---

Let $L=\{1,h,s\}$, with $h=1/2$ and $s=23/25$. Which additional periods raise the infimum of the one-charge Parseval relaxation? The answer is not monotone in the period. Every single period in $[.730,.9194]\cup[.921,.999]$ raises the infimum. Adding the entire closed interval $[.502,.718]$, however, leaves it unchanged. The statements compare infima, not just the performance of one trial density. All decimals used as endpoints or bounds below are exact rationals.

## The optimization problem and the result

Extend a real $p\in L^2[0,1]$ by zero and require $p\ge0$ and $\int p=1$. Write $n=\|p\|_2^2$, $F=3-n$, $K(x,y)=|x-y|$, and $C=\langle p,Kp\rangle$. Put
$$J_j(p)=j\int_0^j\left|\sum_{k\in\mathbb Z}p(u+kj)\right|^2\,du.$$
For a set of periods $S$, define $V(S)$ as the infimum of $2/c$ over triples $(p,\alpha,c)$ with $c>0$, $0\le\alpha<F-C$, satisfying
$$ c(3-J_j(p))\le F-C+(c/j-1)\alpha\quad(j\in S). \tag{1}$$
There is one $\alpha$ for *all* periods. At fixed $(p,\alpha)$ feasibility persists as $c$ decreases: in $c(3-J_j-\alpha/j)\le F-C-\alpha$ a negative coefficient of $c$ imposes no restriction.

**Theorem.** For the base above,
$$
\begin{aligned}
 V(L\cup\{j\})&>2.3735432401044>V(L)
 &&(j\in[.730,.9194]\cup[.921,.999]),\\
 V(L\cup[.502,.718])&=V(L).
\end{aligned}
$$
In the second line every sufficiently near-optimal base triple passes the full extra band with its *existing* charge. In the first line the set of individually nonredundant periods is disconnected: the intervening period $.920$ is already in $L$. This does not identify its components, nor show that every period would be indispensable if the others were imposed together.

## The base certificate and localization

Use the positive six-cell, piecewise septic trial $p_0$ of [S31](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.88), with endpoints $0,1-s,s-h,h,h+1-s,s,1$ and rational coefficients normalized to mass one. Write $n_0=\|p_0\|^2$, $C_0=C(p_0)$ and set
$$
 \mu_-=.15737789554043,\quad\mu_t=.15737789554151,\quad
 c_t=1-\mu_t,\quad c_u=1-\mu_- .
$$
Here $c_u$ is excluded, not a feasible target. S31 gives $2.3735432401013<V(L)<2.3735432401017$. It provides a feasible triple with $c=1-.15737789554051>c_t$. We recall the localization argument so that proximity of the unknown optimum to $p_0$ is not an assumption.

For $1/2\le x<1$ put $U_xp(t)=p(t+x)$ with zero extension; $D_x=x(I+U_x+U_x^*)$ and $J_x=\langle p,D_xp\rangle$. On the paired end segments $D_x$ has eigenvalues $0,2x$ and on the unpaired interior it is $xI$; thus $0\le D_x\le 2xI$. Write $A_h=(1+h)I-h^2(U_h+U_h^*)/(1-h)$, $\lambda=.14279053238086$, $c=1-\mu$ and $w=h(s-c)/(c(s-h))$. S31 combines the $(1,h)$ necessary inequality with the charge-canceling $(h,s)$ inequality, obtaining
$$
 Y_\mu(p)=C+\langle p,T_\mu p\rangle-3\mu\le0,\qquad
 T_\mu=(1-\lambda)\mu A_h+\lambda[I-c(wD_h+(1-w)D_s)].
$$
This is necessary when $h<c<s$. Since $cw$ is affine and $\|A_h\|\le2$, $\|dT_\mu/d\mu\|\le M_1=2(1-\lambda)+\lambda(2h^2+2s^2)/(s-h)$. Feasibility at $c_t$ gives $Y_{\mu_-}(p)\le(3+3M_1)(\mu_t-\mu_-)$ since $n<3$. On the other hand S31's signed mean-zero gap $g=.04$ gives
$$
 Y_{\mu_-}(p)\ge Y_{\mu_-}(p_0)-2\|Z\|D+.04D^2,\quad D=\|p-p_0\|_2,
$$
where $Z$ is the mean-zero projection of $(K+T_{\mu_-})p_0$. The trial has $Y_{\mu_-}(p_0)>7.83963\,10^{-14}$, $\|Z\|^2<6.356\,10^{-20}$ and $n_0<1.05$. The bundled S31 checker replays the gap, the residual and the three original slacks at its feasible witness. At $R=.000018$, $.04R^2-2(2.522\,10^{-10})R>(3+3M_1)(\mu_t-\mu_-)$; the quadratic is increasing thereafter. Hence $D<R$ for every base triple at $c_t$, or above it by downward closure. In particular $\|p\|+\|p_0\|<3$.

## Individually necessary periods, below and above the crossing

For the rest of this section take $c=c_t$ and $\mu=\mu_t$. The unit test gives $\alpha\le F-C/(1-c)$. For $h<j\le c$ the charge coefficient $c/j-1$ is nonnegative, so substituting this upper bound in (1) gives the necessary inequality $C-\mu B_j\le0$, where
$$B_j=3-(1+j)n+\frac{2j^2}{1-j}\int p(x)p(x+j)\,dx.$$
At $j=c$ no charge is used. At the trial, $(1-j)(C_0-\mu B_j(p_0))$ equals
$$P_-(j)=(1-j)[C_0-\mu(3-n_0)]+\mu j[n_0-J_j(p_0)].$$
The absolute change of the uncleared surplus is at most $3[1+\mu(1+j+j^2/(1-j))]D$. Indeed $\|K\|\le1$ and $\|U_j+U_j^*\|\le1$ on the paired ends.

Substitution of the unit *upper* bound is invalid for $j>c$. Instead average the $h$ and $j$ inequalities with weights $v=h(j-c)/(c(j-h))$ and $1-v$. Both are nonnegative for $h<c\le j<1$, and $v/h+(1-v)/j=1/c$. Thus
$$E_j=C+n-3\mu-c[vJ_h+(1-v)J_j]\le0.$$
At the trial its numerator $(j-h)E_j(p_0)$ is
$$P_+(j)=(j-h)(C_0+n_0-3\mu)-h(j-c)J_h(p_0)-j(c-h)J_j(p_0).$$
The squared-form operator $I-c[vD_h+(1-v)D_j]$ has norm at most one by $0\le D_x\le2xI$ and $c<1$. Together with $\|K\|\le1$ this gives $|E_j(p)-E_j(p_0)|<6R$, with no singular factor near $j=1$.

## A continuum that the same charge already passes

Any sufficiently near-optimal base triple has $c_t\le c<c_u$. At $c_t$ its half-period test gives
$$ b=c_t/h-1>0,\quad H(p)=c_t(3-J_h)-F+C,\qquad \alpha\ge H(p)/b.$$
This is a *lower* bound on the actual charge; it need not be attained. For $j\in[.502,.718]$ we have $c_u/j-1>0$. Consequently
$$A_j(p)=F-C-c_u(3-J_j)+(c_u/j-1)H(p)/b\ge0$$
suffices for the actual $\alpha$ to pass (1) at $c_u$ for this new test, hence also at the actual $c$. The argument imposes no base feasibility at $c_u$. On $l\le j\le t$ the absolute perturbation from trial to feasible $p$ is bounded by
$$3\left[2+2c_ut+\frac{c_u/l-1}{b}(2+2h c_t)\right]R.$$
This follows by applying the bounds for $I,K,D_h,D_j$ to the quadratic forms. We bound $j A_j(p_0)$ jointly on two pieces.

## Exact continuum certificates

Let $R_j=\int p_0(x)p_0(x+j)\,dx$. Between two adjacent differences of cell endpoints, each contributing pair of cells gives an integral of degree at most fourteen in $(x,j)$ between affine endpoints in $x$. Hence $R_j$ has degree at most fifteen there, $J_j=j(n_0+2R_j)$ has degree at most sixteen, and each required numerator has degree at most seventeen. Endpoints follow by continuity, including when a contributing interval collapses.

On each of the six closed pieces below, take the least degree-seventeen Bernstein coefficient of the numerator and divide by the largest positive denominator ($1-l$, $t-h$, or $t$, respectively). Subtract the uniform perturbation bound above. The following are strict lower bounds on the remaining margin. A positive exclusion margin contradicts the relevant necessary inequality for *every* feasible density; a positive admission margin verifies the sufficient inequality for *every* such density.

| Role | Period interval | Margin exceeds |
|:-----|:----------------|---------------:|
| Exclusion using unit charge bound | $[.730,.840]$ | $.00066440$ |
| Exclusion using unit charge bound | $[.840,c_t]$ | $.01613095$ |
| Exclusion using charge cancellation | $[c_t,.9194]$ | $.00008829$ |
| Exclusion using charge cancellation | $[.921,.999]$ | $.00001271$ |
| Admission using half-period charge bound | $[.502,.580]$ | $.00019434$ |
| Admission using half-period charge bound | $[.580,.718]$ | $.00031524$ |

For the excluded bands no triple is feasible at $c_t$ or above it, so $V(L\cup\{j\})\ge2/c_t>2.3735432401044$. No attainment is needed. For the admitted band, a minimizing sequence for $L$ eventually has $c\ge c_t$ by the strict feasible witness. Its tail is feasible for every extra period at once. The reverse inequality follows by inclusion. This proves equality of the infima.

## Reproduction and limits

In the verification directory run `python3 s31.py`, `python3 base_contract.py`, `python3 s32.py`, `python3 s33.py` and `python3 direct.py` (standard library only). Two independent algorithms cover the full intervals. The first integrates folded functions on $[0,j]$, solves the eighteen-point rational Bernstein system and checks a nineteenth exact evaluation on each piece. The second explicitly integrates all intersecting pairs of shifted cells as symbolic polynomials in $j$, computes $C_0=2\int_0^1 G(x)(1-G(x))dx$ from the trial distribution function $G$, and converts power coefficients to Bernstein coefficients directly, without sample nodes. Both yield the listed bounds. The endpoint decimals are certificates, not transition locations. This is a result about static sampling constraints, not a new arithmetic slope bound or an N-wave dynamical solution. AI-assisted research draft; human peer review pending.
