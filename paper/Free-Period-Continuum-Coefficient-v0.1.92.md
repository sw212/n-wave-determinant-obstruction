---
title: "The continuum coefficient for a free period in a three-period sampling optimum"
subtitle: "S39: a certified numerical interval and the unique first-order response"
date: "2 January 2027"
geometry: margin=0.85in
---

## Result

Extend a nonnegative real density $p\in L^2[0,1]$ of mass one by zero. Write $n(p)=\int p^2$, $C(p)=\iint |x-y|p(x)p(y)\,dx\,dy$, $F_0(p)=3-n(p)$ and $J_j(p)=j\int_0^j|\sum_{k\in\mathbb Z}p(u+kj)|^2\,du$. Maximize $c>0$ with one common charge $0\le \alpha<F_0-C$ and the slacks
$$
S_j=F_0-C+(c/j-1)\alpha-c(3-J_j)\ge0\qquad(j\in L).
$$
Write $V(L)$ for the infimum of $2/c$. Fix $L=\{h,s,1\}$ with $h=1/2$, $s=23/25$. Its unique solution $(q,\alpha_*,c)$ and free crossing $\chi$ are those of [S34–S36](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.90). For every nonempty $A_t\subset[\chi,\chi+t]$ with $\sup A_t=\chi+t$, as $t\downarrow0$,
$$
V(L\cup A_t)-V(L)=k\,t^2+o(t^2),\qquad 0.06874<k<0.06988.
$$
The limit, uniform in the indicated choice of $A_t$, was derived in [S38](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.91). The numerical enclosure is new. We give a continuum certificate, not an extrapolation from meshes. Each feasible family within $o(t^2)$ of the perturbed optimum has the same strong first-order density response. No pinned-contact linear coefficient, all-period optimum, arithmetic exponent or change in an RH-conditional bound follows.

## Coercive inverse and rigidity

Put $m=1-c$, $K(x,y)=|x-y|$, $U_j p(x)=p(x+j)$ with zero extension, $D_j=j(I+U_j+U_j^*)$ for $j\ge h$ up to $1$. Set $\alpha(p)=n(p)-J_h(p)$, $G_p(j)=J_j(p)-n(p)+(1/j-1)\alpha(p)$ and $a=-G_q'(\chi)>0$. Write $\lambda$ for an actual maximizing base multiplier in the S35 certificate box, and $P$ for projection onto functions of mean zero. The S35 signed quadratic Hessian in energy normalization is $Q=K+T$; on shift fibres,
$$
 T=dI+A(U_h+U_h^*)+b(U_s+U_s^*),
 \quad w=\frac{h(s-c)}{c(s-h)},
$$
$$
 d=(1-\lambda)m(1+h)+\lambda[1-c(wh+(1-w)s)],\quad
 A=-(1-\lambda)m/2-\lambda cwh,\quad b=-\lambda c(1-w)s.
$$
Use the real $L^2$ inner product, $l=-2P[K+m(2I-D_h)]q$, $W=\{1,l\}^\perp$, and
$$
g=2[(D_\chi-I)+(1/\chi-1)(I-D_h)]q .
$$
S38 gives $l\ne0$, $\langle z,Qz\rangle\ge\gamma\|z\|_2^2$ on the mean-zero space with $\gamma=.039$, and
$$
Qf_*=g-\beta-\tau_* l,\quad f_*\in W,\quad
D=\langle g,f_*\rangle>0,\quad
k=\frac{2a^2}{c^2 B D},\quad B=C(q)/m .
$$
Here $B=(F_0(q)-C(q)-\alpha_*)/c=C(q)/m$ because the bound at $j=1$ is tight. The inverse on $W$ and its two multipliers are unique. Reflection $x\mapsto1-x$ preserves the problem, hence $q$ by base uniqueness and $l,g,f_*$ by the equations and inverse uniqueness.

For near-optimal triples $(p_t,\alpha_t,c_t)$, S38 bounds $v_t=(p_t-q)/t$ in $L^2$ and shows that each weak accumulation point $v$ belongs to $W$ with $\langle g,v\rangle\ge a$. The upper bound on $\limsup\langle v_t,Qv_t\rangle$ is $a^2/D$. Coercivity, weak lower semicontinuity and equality in energy Cauchy–Schwarz identify the sole possible weak limit $v=a f_*/D$ and force convergence of energies. Expanding $\langle v_t-v,Q(v_t-v)\rangle$ gives **strong** convergence. The positive weighted slack identity in S37 has sum $(B+o(1))(c-c_t)-t^2\langle v_t,Qv_t\rangle=o(t^2)$: every weight stays positive, so each base slack is $o(t^2)$. The exact identity $S_h-S_1=c_t(\alpha_t-\alpha(p_t))$ gives $(\alpha_t-\alpha_*)/t\to2\langle(I-D_h)q,v\rangle$. No attainment for the perturbed sets is required.

## Alternative seven-scalar characterization

Let $Y=Kf_*+\beta$. On each translated-sheet block the S35 matrix $T$ is constant and invertible by its diagonal dominance. Therefore
$$
Y''+2T^{-1}Y=2T^{-1}(g-\tau_*l),\qquad f_*=T^{-1}(g-\tau_*l-Y).
$$
Match $Y,Y'$ at physical joins, and take $Y'(0)=Y'(1)=0$, $\langle l,f_*\rangle=0$. Conversely $Y''=2f_*$ and these endpoint conditions imply $\int f_*=0$, and $Y-Kf_*$ is constant. The four-sheet block uses offsets $0,.42,.5,.92$ on $[0,.08]$; the two-sheet block uses $0,.5$ on $[.08,.42]$. The additional cuts in physical coordinates from the translates of $q$ in $g$ are $\chi,\chi+.08,.92-\chi,1-\chi$. None is internal to the four-sheet base; the two-sheet ordered cuts are $.92-\chi,\chi-.5,1-\chi,\chi-.42$. Their ordering holds at both endpoints of the bracket below, hence throughout by affinity. Continue $Y,Y'$ through forcing jumps, without imposing continuity on $f_*$.

Reflection acts on each base by reversal about $.04$ or $.25$ and pairs its sheets. At each midpoint choose $Y$ even and $Y'$ odd under the sheet pairing: four independent scalar initial data on the first block, two on the second. With $\tau_*$ there are seven. The equations are continuity of both $Y,Y'$ at $.08,.42$, derivative zero at $.5$, derivative zero at $0$, and $\langle l,f_*\rangle=0$; all remaining relations follow by reflection. The square system has zero homogeneous kernel: the corresponding $f\in W$ satisfies $\langle f,Qf\rangle=0$, so $f=0$; $Y$ is constant and $Y+\tau l=0$, hence both vanish. This characterization is independent of the following numerical certificate.

## Crossing and slope with zero-extension jumps

The versioned checker contains the six normalized degree-seven polynomials $p_0$ of S31. S34–S36 give $\|q-p_0\|_2\le R=2.2\,10^{-7}$, sheetwise one-sided trace error at most $e=.00009$, $\|q'\|_\infty\le1/.067$ on its open sheets, and
$$
m\in[.157377895540471,.157377895540472],\quad
|\lambda-.14279053238086|\le10^{-5}.
$$
Bernstein bounds give $0\le p_0<U=1.281$, $|p_0'|<L_0'=3.78$ on the open pieces, and zero-extended variation $<V_0=5.868$. Let $J_1,J_2$ be respectively the sums of absolute and squared jump sizes including the two endpoints ($J_1<1.958$, $J_2<.924$). From the spectra of $D_j$ on one-/two-element fibres, $\|D_j-I\|\le1$ for $h\le j\le1$. Thus $|G_q-G_{p_0}|\le2(1.025)R/j$. Exact polynomial integrations and S36's signed derivative interval force
$$
 l_0=.721360<\chi<.721367=u_0.
$$
For $R_p(j)=\int p(x)p(x+j)\,dx$, differentiate $R_q-R_{p_0}$ by leaving $q-p_0$ undifferentiated in each of the two product-difference summands (use the opposite shift in the second). The regular parts cost at most $R(1/.067+3.78)$. The singular parts cost at most $e(2J_1+12e)$: five internal jump discrepancies cost $2e$ each and the two boundary discrepancies $e$ each. No shifted jump coincides with a jump in the other factor anywhere in this bracket. Thus the error in slope is at most
$$
9R+2u_0[R(1/.067+3.78)+e(2J_1+12e)]+3R/l_0^2<.000518,
$$
using $3R$ for each mass-square, correlation or charge discrepancy. On this interval $jG_{p_0}(j)$ is polynomial in $j$ of degree at most 17: each overlap has fixed linear endpoints, two degree-seven factors and a single integration. Its Bernstein coefficients after differentiating give bounds on $-j^2G_{p_0}'$. An independent calculation instead integrates $p_0(x)$ against the regular and all endpoint-atomic parts of $dp_0(x+j)$ and verifies the numerator at 18 rational nodes, an identity test for the full polynomial. Exact $C(p_0)$ and the bound $|C(q)-C(p_0)|<3R$ now give
$$
.20830<a<.20936,\qquad 1.90677<B<1.90679 .
$$

## An a posteriori bound in the continuous tangent space

Let $N=2200$, $d_0=1/N$, $j_0=1587/N$, $\delta=\max(j_0-l_0,u_0-j_0)$ and $E$ the projection onto equal cells. All base jumps occur at grid boundaries; shifts at $h,s,j_0$ and their adjoints preserve the step and orthogonal spaces. Round $Ep_0$ to $10^{-10}$ in each bin, obtaining $q_d$ with pointwise error $\rho=5\,10^{-11}$. Put $e_a=R+\rho$ and
$$
L_0=\min\{3.78d_0/2,\sqrt{n(p_0)-\|q_d\|^2+2\rho(1.001)+2\rho^2}\}.
$$
Either entry bounds $\|(I-E)p_0\|_2$, by the Lipschitz bound and orthogonality respectively; the square root is rounded upward in code. The rounded witness obeys $\|q_d\|_1<1.001$, $\|q_d\|_2<1.025$. With box midpoints $M,\lambda_0$, take $Q_d=E(K+T_{M,\lambda_0})$ on the step space. Since each partial swap has norm at most one, the four-corner bound on the sum of absolute coefficient differences gives $\|T-T_{M,\lambda_0}\|\le u=.000014$ throughout the separately affine box.

Define $n_d=-2PE[K+M(2I-D_h)]q_d$, $g_d=2[(D_{j_0}-I)+(1/j_0-1)(I-D_h)]q_d$. Use the integer witness supplied in the checker, center it to obtain a rational step function $f$, and set $\tau=-5.351456$. Compute
$$
r_d=P(g_d-\tau n_d-Q_df),\qquad S_d=2\langle g_d-\tau n_d,f\rangle-\langle f,Q_df\rangle .
$$
The cell averages of $|x-y|$ are center distances off the diagonal and $d_0/3$ on it. Finite sums are exact. No optimality assumption on $f$ or this multiplier is made.

Here are all allowances lifting the certificate to the continuum. For any $b$, $\|(I-E)Kb\|_\infty\le d_0\|b\|_1/2$ by the kernel Lipschitz bound and averaging distance in a cell. Put $\Delta m=5\,10^{-16}$ and $m_+=.157377895540472$. Bounds for $\|l-n_d\|_2$ and $|\langle l-n_d,f\rangle|$ are respectively
$$
\eta_n=2[(1+2m_+)(e_a+L_0)+d_0(1.001)/2+2\Delta m(1.025)],
$$
$$
\nu_n=2\|f\|[(1+2m_+)e_a+d_0 L_0/2+2\Delta m(1.025)] .
$$
In the second estimate, $(I-E)p_0$ is orthogonal to $(2I-D_h)f$ and $EKf$. For $i=1,2$ define
$$
 t_i=2\delta(3+l_0^{-2})\|p_0\|_i+4u_0v_i,\quad
 v_1=V_0\delta,\quad
 v_2=\min\{\sqrt{U V_0\delta},\,3.78\delta+\sqrt{J_2\delta}\}.
$$
The $L^1$ translation bound comes from variation; nonnegativity and the range $[0,U]$ then give the first $L^2$ bound. For the other, integrate the regular part of the zero-extended derivative over a translation interval and add the jump rectangles; their supports are disjoint because $\delta$ is less than the minimum spacing of the original interfaces. Their squared norm is the interval length times $J_2$. Splitting changed coefficients from the two changes of shift in $D_j$ gives the displayed $t_i$. The half-fold $I-D_h$ has norm at most one in either space. Testing the $j_0$ part against step functions removes the $L_0$ projection cost. Thus
$$
\|g-g_d\|_2\le\eta_g=2(e_a+L_0)/l_0+t_2,\qquad
|\langle g-g_d,f\rangle|\le\nu_g=2e_a\|f\|/l_0+t_1\|f\|_\infty.
$$
Notably this does not bound a change in translation in operator norm.

For $S=2\langle g-\tau l,f\rangle-\langle f,Qf\rangle$ and $r=P(g-\tau l-Qf)$ set
$$
E_S=2(\nu_g+|\tau|\nu_n)+u\|f\|^2,\quad
R_s=\|r_d\|+\eta_g+|\tau|\eta_n+(u+d_0/2)\|f\|,
$$
$$
E_f=\frac{|\langle n_d,f\rangle|+\nu_n}{\|n_d\|-\eta_n}.
$$
They bound $|S-S_d|$, $\|r\|$ and $\operatorname{dist}(f,W)$ respectively; for the last, $f$ already has mean zero and the remaining unit normal is $l/\|l\|$. The denominator is positive. As $D$ is the supremum of $2\langle g-\tau l,z\rangle-\langle z,Qz\rangle$ over $W$, expand about $f$. Completing a square on the full mean-zero subspace bounds the supremum above; testing the projected witness in $W$ and using $\|Q\|\le3$ bounds it below:
$$
S_d-E_S-2R_s E_f-3E_f^2\ \le D\ \le S_d+E_S+R_s^2/.039 .
$$
Directed rational evaluation gives $R_s<.01310$, $E_f<.000028$, $E_S<.000726$, and $.92663<D<.93249$. Combining the nonrounded enclosures of $a,B,D,c$ in the formula for $k$ proves the headline interval. The decimal endpoints there are checked with rational comparisons, not floating-point display values. Its width divided by its lower endpoint is below $1.66\%$.

## Reproduction and limits

Run `python3 verify.py`, followed by `python3 independent.py`, from the verification folder. The first rational computation checks the polynomial, lifted residual and interval. The second accumulates both integer-kernel products by direct distance sums, differentiates the smooth and atomic terms independently, and reassembles the saddle error budgets. Reference texts record the expected output. Bounds on the true base pair and true density are imported from the dated upstream papers, not inferred from the trial values. The prospective boundary-layer problem for the pinned contacts at $s,1$ is separate. AI-assisted research draft; not externally peer reviewed.
