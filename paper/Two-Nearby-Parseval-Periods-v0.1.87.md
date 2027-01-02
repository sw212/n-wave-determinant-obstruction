---
title: "Two nearby lattice periods are independently necessary"
subtitle: "D31-S28/S29 | A five-period Parseval relaxation"
date: "2 January 2027"
geometry: margin=0.85in
---

Let $h=1/2$, $d=\pi^2/12$, $r=21/25=.840$ and $q=421/500=.842$. Write $V(S)$ for the infimum of $2/c$ in the one-common-charge necessary-test relaxation with the periods in $S$, defined below. The fifth period costs more than either neighboring rational period costs separately:
$$
\begin{aligned}
2.37332511586300
  &< V(\{1,h,r,q\})=V(\{1,h,d,r,q\})
   <2.37332511586305,\\
V(\{1,h,d,r\})&<2.37328885084157,\\
V(\{1,h,d,q\})&<2.37332507922516 .
\end{aligned}
$$
The equality is exact; it does not depend on resolving the $5\times10^{-14}$ bracket. The old irrational period becomes redundant near these optima. In the system without $q$, an entire interval of old periods is redundant. These statements are about the method's necessary tests. Only the lower bound on $V$ transfers to the method with all lattice tests; **neither numerical endpoint is a new bound on the actual arithmetic slope**.

## Common-charge test

Extend a real nonnegative $p\in L^2[0,1]$ of integral one by zero. Write $n=\|p\|^2$, $C(p)=\iint |x-y|p(x)p(y)\,dx\,dy$, $F=3-n$, and require $n+C<3$. Set $J_s=s\int_0^s|\sum_jp(u+js)|^2\,du$. As in [S27](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.86), use a common charge $\Gamma\ge0$, intercept $a'<2$, $c=(F-C-2\pi\Gamma)/(2-a')>0$, and require $a'\le J_s-1+2\pi\Gamma/s$ for each $s\in S$. In particular $C>0$ for an admissible density.

Let $U=1-C/F$ and $z=2\pi\Gamma/F$. The unit test gives $c\le U<1$ and $0\le z\le(U-c)/(1-c)$. For other periods, $c(3-J_s)/F\le U+(c/s-1)z$. When every nonunit period is below $c$, the largest allowed $z$ is jointly best. Substitution gives $C\le(1-c)B_s$, with
$$
B_s=F-\frac{s(n-J_s)}{1-s}
=3-(1+s)n+\frac{2s^2 R_s}{1-s},\qquad R_s=\int p(x)p(x+s)\,dx
$$
for $1/2\le s<1$. Conversely, given $c\le U$ and the budget inequalities, take $z=(U-c)/(1-c)$, $a'=2-F(U-z)/c$. In fact $J_h\le n$, so the half test implies $c\le U$. All the tests considered here are at most $q$ except the unit test. The opposite branch $c\le q$ has $2/c\ge2/q>2.375$, already above both brackets.

## A lower certificate on the signed continuum

For zero-extended shifts $U_sf(x)=f(x+s)$, put $A_s=(1+s)I-s^2(U_s+U_s^*)/(1-s)$ so that $B_s=3-\langle p,A_sp\rangle$. Write $B$ for a convex combination with weights $w_s$ and $T=\mu\sum_s w_sA_s$. For a signed mean-zero $f$ the distance quadratic equals $-2\int_0^1|\int_0^x f|^2dx$. Expanding in the normalized Neumann cosines, its eigenvalues on this subspace are $-2/(j\pi)^2$, $j\ge1$. With $a_0=1/(2\pi^2)$ and $\phi(x)=\sqrt2\cos(\pi x)$,
$$C(f)\ge-a_0\|f\|^2-3a_0|\langle f,\phi\rangle|^2.$$
Consequently if $M=T-(g+a_0)I>0$ and $3a_0\langle\phi,M^{-1}\phi\rangle\le1$, weighted Cauchy--Schwarz yields $C(f)+\langle f,Tf\rangle\ge g\|f\|^2$ on the whole signed mean-zero subspace.

For the mixture of $h$ and $s\in\{r,q\}$ with respective weights $1-\beta,\beta$, put $e=1-s$ and $b=s-h$. Apart from endpoints the interval decomposes into translates of the four-point fiber with offsets $(0,h,b,s)$ over $0<u<e$, and the two-point fiber $(0,h)$ over $e<u<b$. This covers $[0,1]$ once since $b+e=h$. The matrix for $M$ has constant diagonal $\mu[(1-\beta)3/2+\beta(1+s)]-g-a_0$, half-edge entries $-\mu(1-\beta)/2$, and the long-edge entry $-\mu\beta s^2/(1-s)$. On base interval $[l,k]$ the integral of the product of first modes with offsets $o_i,o_j$ is
$$
(k-l)\cos(\pi(o_i-o_j))+
\left.\frac{\sin(\pi(2u+o_i+o_j))}{2\pi}\right|_{l}^{k}.
$$
Cofactor inversion, Sylvester's criterion, this integral and outward arithmetic give the following bounds for $g=.05$ (the two-point block shares the first two minors).

- For $s=r$, throughout $.10473\le\beta\le.10475$ and $.15728\le\mu\le.15730$, the four leading minors exceed $.14085$, $.01488$, $.0020960$, $.0001165$, respectively, and the rank-one ratio is below $.75551$.
- For $s=q$, throughout $.10082\le\beta\le.10084$ and $.15729\le\mu\le.15732$, the minors exceed $.14069$, $.01479$, $.0020808$, $.0001182$, respectively, and the ratio is below $.76333$.

For the mixed three-shift S29 certificate use weights $t=.0032914545559253$ at $r$, $v=.1004954921208200$ at $q$, and $1-t-v$ at $h$. In the preceding $q$ row take $\beta=v/(1-t)$. The residual pure $r$ form has gap at least $g_r=-2/\pi^2+\mu(1+r-r^2/(1-r))$: the shift plus its adjoint exchanges disjoint end segments with norm one, and the cosine bound gives $C(f)\ge-2\|f\|^2/\pi^2$. Mixing the *full* forms, including the distance term, gives $G=(1-t)g+t g_r>.04783$ at the lower probe. This proof is not an inference about arbitrary functions from an eigenvalue on a finite grid.

## Exact trials and enclosures

Let $p_0$ be a candidate normalized by its exact mass, and $Kp_0(x)=\int|x-y|p_0(y)\,dy$. Set $Y=C(p_0)-\mu B(p_0)$ and $Z=(I-P_{\rm const})(Kp_0+Tp_0)$. For any mass-one signed $p=p_0+f$,
$$
C(p)-\mu B(p)\ge Y+2\langle Z,f\rangle+G\|f\|^2
                  \ge Y-\|Z\|^2/G .
$$
A positive last expression excludes feasibility at all $1-c\le\mu$: all feasible $B_s>0$. A direct witness at a slightly larger $\mu$ supplies the upper side. More explicitly, $B_s<17$ here since $2R_s\le n<3$ and $s\le q$; a uniform strictly positive surplus yields a strictly positive separation in $1-c$. The rounded endpoints below also lie strictly outside the certified rational probe images.

For **S28**, take $\beta=.1047366046509$ at $r$ and the complementary weight at $h$. The six explicit integer quintics in `s28.py`, in left-to-right unit cell coordinates on $0,e,b,h,h+e,r,1$ ($s=r$), specify $p_0$ after normalization. With lower and upper probes $\mu_-=.15728757614527$, $\mu_+=.15728757614531$, one has $\|Z\|^2<1.251\times10^{-17}$ and $Y-\|Z\|^2/.05>2.89\times10^{-14}$ at $\mu_-$. Both separate surpluses $C(p_0)-\mu_+B_s(p_0)$ are below $-1.63\times10^{-14}$. Hence
$$2.37328885084144<V(\{1,h,r\})<2.37328885084157.$$

For **S29**, use the 500 integer quadratics in `s29polys.txt` on equal cells of length $1/500$; $h,r,q$ shift whole cells by $250,420,421$. With $\mu_-=.157300453009052$ and $\mu_+=.157300453009061$, the squared residual is less than $1.078\times10^{-20}$. The trial surplus exceeds $4.4779\times10^{-15}$, and the signed global surplus exceeds $4.4777\times10^{-15}$. All three separate upper-probe surpluses are below $-9.30\times10^{-15}$. In both certificates the constant plus negative monomial coefficients bounds each raw trial strictly above zero on its cell, and exact integration checks $n<1.05$ and $n+C<3$. Thus the upper probes are feasible, using the single saturated charge, not separate charges. Applying $2/(1-\mu)$ proves the claimed rational-four bracket.

## When the old period can be removed

For any rational-system feasible $p$ with $1-c\le\mu_++\epsilon$, set $D=\|p-p_0\|$. The mixed budget, $B<17$ and $Y>0$ imply
$$GD^2-2\|Z\|D<17(\mu_+-\mu_-+\epsilon).$$
In S28 put $\epsilon=10^{-13}$ to deduce $D<8\times10^{-6}$; in S29 put $\epsilon=10^{-14}$ to get $D<4\times10^{-6}$. In each case the quadratic is increasing at and beyond the indicated radius. The distance operator has norm at most one by the Schur test. Since $\|p\|+\|p_0\|<3$ and $\|A_d\|\le1+d+d^2/(1-d)$, the change in $\mu_-B_d-C$ from the trial to $p$ has magnitude less than $6D$.

In S29, $411/500<d<412/500$. Splitting each overlap when the shifted argument crosses a cell boundary gives 89 pieces of length $1/500-\delta$ and 88 pieces of length $\delta$, where $\delta=d-411/500$. Integration gives $\mu_-B_d(p_0)-C(p_0)>.00012156$. The last perturbation bound leaves slack greater than $.00009$ for every trial in the sublevel set. The budget is positive, so increasing from $\mu_-$ to $1-c$ preserves slack. Eventually every minimizing sequence enters this set by the explicit upper witness. The same charge now passes $d$, proving equality of the two S29 infima by set inclusion. No minimizing density or uniqueness assumption is needed.

In S28 a stronger uniform equality holds:
$$V(\{1,h,r\})=V(\{1,h,r\}\cup[4/5,33/40]).$$
This interval includes $d$. For $s$ in the interval the only internal boundaries for $R_s(p_0)$ are $r-s$ and $e=1-r$. The respective unshifted/shifted cell pairs are $(0,4),(0,5),(1,5)$ (zero based). The numerator
$$Q(s)=(1-s)[\mu_-(3-(1+s)n)-C]+2\mu_-s^2R_s(p_0)$$
has degree at most thirteen: products of two affine-composed quintics have total degree at most ten, and integration between affine endpoints raises it by at most one. At fourteen rational nodes, the checker computes these polynomial values and converts Newton forward interpolation to degree-thirteen Bernstein coefficients. All exceed $.00001904$. Thus the trial slack is at least $.00001904/.2$. The same Lipschitz bound $6D$ holds uniformly for $s\le.825$, leaving slack above $.0000472$. Every period is below the relevant $c$, so the one saturated charge works throughout the interval. This continuum statement is for S28; no such transfer to S29 is required for the theorem.

## Why neither close rational period can be deleted

Deleting $q$ leaves the S28 upper witness, including the old period. To delete $r$, take the separate six quintics labeled `oldcs` in `check.py` on the same six-cell partition with $s=q$. With $\mu=.15730044$, all three slacks $\mu B_s-C$ at $s=h,d,q$ exceed $3.8\times10^{-9}$. The witness is strictly positive, has $n+C<3$, and $c=1-\mu>q$. Its cost is $2.373325079225151\ldots$, strictly below the full joint lower bound. Thus the maximum of the two single-neighbor infima is strictly smaller than the joint infimum, even retaining $d$ in both comparisons. This is stronger than observing that one numerical trial fails an added test. We do not infer unique saddle weights or a global optimizer for all periods.

## Reproduction and limits

Run `python3 s28.py` and `python3 check.py` in the verification directory. Both use rational outward arithmetic, Machin's formula and explicit Taylor remainders for trigonometric evaluations. The optional NumPy/SciPy trial generator is provenance, not a proof input. The separate standard-library `audit.py` recomputes rational folded norms by integration on the *folded base* and computes $C=2\int A(1-A)$, where $A(x)=\int_0^x p$. For the residual it uses $Kp(x)=2xA(x)-2\int_0^x yp(y)\,dy+\int_0^1 yp(y)\,dy-x$; integrals are exact closed Newton--Cotes rules at sufficient degree. The independently recovered squared residuals are $1.250133269113\times10^{-17}$ and $1.077775826468\times10^{-20}$ (rounded). In S29 the direct folds give $J_h=1.002916966133$, $J_r=1.032518020833$, $J_q=1.032621419794$. The rigorous near-optimal redundancy and signed coercivity are essential: folding a trial alone cannot establish the exact equality of infima.

The [arithmetic upper bound under RH](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.72) remains $2.389446297372029\ldots$; the arithmetic lower bound remains 2. A method obstruction is not an arithmetic extremizer or a finite realizable pair certificate. AI-assisted research draft; human peer review pending.
