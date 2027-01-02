---
title: "Quadratic and linear costs of additional periods at a sampling optimum"
subtitle: "S37–S38: the free crossing and the two pinned contacts"
date: "2 January 2027"
geometry: margin=0.85in
---

## Problem and inputs

For a nonnegative real density $p$ in $L^2[0,1]$ of mass one, put $n=\|p\|_2^2$, $F=3-n$, $K(x,y)=|x-y|$, and $C=\langle p,Kp\rangle$. Extend the density by zero. Its folded-square reading at period $j>0$ is
$$
J_j=j\int_0^j\left|\sum_{k\in\mathbb Z} p(u+kj)\right|^2du.
$$
Maximize $c>0$ using one common charge $0\le\alpha<F-C$ and the inequalities $S_j=F-C+(c/j-1)\alpha-c(3-J_j)\ge0$ for all periods in the imposed set. Denote the infimum of $2/c$ by $V$. We use [S34–S36](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.90): the three base periods have a unique positive maximizing density, all three constraints bind, and the complete additional-period admission set has a single free endpoint $\chi$ in $(.721348,.721376)$. Here $U_jp(x)=p(x+j)$ with zero extension; for all shifts needed below $J_j=\langle p,D_jp\rangle$ with $D_j=j(I+U_j+U_j^*)$. The signed dual uses the forms $A_m=C-m[F-(n-J_h)]$, $B_m=C+n-3m-c[wJ_h+(1-w)J_s]$ and $Y=(1-\lambda)A_m+\lambda B_m=\langle p,(K+T_{m,\lambda})p\rangle-3m$, where $m=1-c$. The cited base theorem supplies a true interior zero of the minimum of this form at the maximizing multiplier and a gap of at least .039 on the mean-zero subspace. At either side of its certified multiplier rectangle the minimum is strictly negative. All subsequent variation is around that actual contact.

## Uniform cost on the three collars

**Theorem 1.** Let $s=.92$, $h=1/2$, $L=\{h,s,1\}$, and $\chi$ be the unique free crossing of S36. In sufficiently small fixed collars choose any subsets of $[\chi,\chi+\epsilon]$, $[s-\epsilon,s+\epsilon]$, and $[1-\epsilon,1]$. Let $S$ be their union and let $t,u,v$ respectively be the supremal distances of these added periods from $\chi,s,1$ in their own collars (zero for an empty collar). Then uniformly over arbitrary, even infinite subsets,
$$
V(L\cup S)-V(L)\asymp \max\{t^2,u,v\}.
$$
Thus a single period entering the forbidden set at the free crossing costs quadratically, while at the already imposed periods $s,1$ it costs linearly. The constants depend only on this fixed base. The free-crossing coefficient is computed below; no global modulus or all-period optimum is asserted.

**The exact slack identity controls both density and pinned surplus.** Write $S_j(p,\alpha,c)=F-C+(c/j-1)\alpha-c(3-J_j)$; stars denote the optimizing triple. Put $\delta=c_*-c\ge0$, $D=\|p-p_*\|_2$. For all base-feasible triples with small $\delta$, fix the true interior multiplier $\lambda_*$, let $m=1-c$, $w=h(s-c)/(c(s-h))$, and set $b=(c/h-1)/c$. Since $h=1/2$, $1-b=m/c$. In fact
$$
-Y_{m,\lambda_*}(p)= (1-\lambda_*)[bS_1+(1-b)S_h]
                  +\lambda_*[wS_h+(1-w)S_s].
$$
Both bracketed expressions cancel the coefficient of $\alpha$; the first equals $-A_m$ by evaluating it at $\alpha=n-J_h$, and the second is $-B_m$. All three coefficients are uniformly positive on a neighborhood of the optimum. The signed coercivity at $m_*$ and uniform $m$-derivative bound for the quadratic forms on $n<3$ give
$$
gD^2+\sum W_i S_i\le K\delta .
$$
In particular each pinned slack is $O(\delta)$, not just $O(\sqrt\delta)$. Also $S_h-S_1=c(\alpha-n+J_h)$, so continuity of the bounded quadratic forms gives $|\alpha-\alpha_*|\le K(D+\delta)$. For $j$ in the three collars the constraint operators are uniformly bounded. Comparing $S_j/c-S_1/c=J_j-n+(1/j-1)\alpha$ with the starred version, and using the strict negative slope of $G_*$ at $\chi$, shows that a feasible extra period $\chi+d$ requires $k d\le K(\sqrt\delta+\delta)$. Hence $\delta\gtrsim t^2$.

**Necessity at a pinned period.** For $a=s,1$, write $d=|j-a|$ and use only the indicated forbidden sides. The slack difference divided by $c$ is $J_j-J_a+(1/j-1/a)\alpha$; at the star it is $G_*(j)\le-k d$ by S36. Write $D_j=j(I+U_j+U_j^*)$ for the fold operator near these periods; $D_1=I$ a.e. On the fixed vector $p_*$ one has $\|(D_j-D_a)p_*\|_2\le K\sqrt d$. Indeed, extend by zero, and apply $\|\tau_z p_* -p_*\|_2^2\le 2\|p_*\|_\infty {\rm TV}(p_*)|z|$; boundedness and BV were proved in S36. Polarizing the quadratic difference at $p_*$ bounds its change by $K(D\sqrt d+D^2)$; no small operator-norm bound on translations is used. Because the pinned slack at $a$ is $O(\delta)$, feasibility of $j$ implies $k d\le K(\delta+\sqrt{d\delta}+d\sqrt\delta)$. For $d,\delta\le1$ this forces $\delta\gtrsim d$: divide by $d>0$ and use $d\sqrt\delta\le\sqrt{d\delta}$. Taking suprema shows $\delta\gtrsim\max(u,v)$. If $\delta$ is outside the chosen small neighborhood, the bound is automatic after reducing its constant. Since $2/c-2/c_*=2\delta/(cc_*)$, these estimates pass to the infimum without assuming a perturbed optimizer exists.

**There is a genuine tangent direction at the free crossing.** At fixed $c_*$, prescribe $\alpha(p)=n-J_h$, which makes $S_h=S_1$ for every $p$. Consider the two quadratic forms $S_1(p,\alpha(p),c_*)$ and $S_s(p,\alpha(p),c_*)$, and let $E$ be the real span in $L^2[0,1]$ of their two gradients at $p_*$ and the mass gradient $1$. The functions in $E$ are continuous on a neighborhood of $\chi$: they are combinations of $Kp_*,p_*,D_h p_*,D_s p_*,1$. Any discontinuity must belong to the six sheet endpoints or their $\pm h,\pm s$ translates (all rational multiples of .02). None is near the bracket for $\chi$.

In contrast, the gradient at $p_*$ of $G_\chi(p)=J_\chi(p)-n+(1/\chi-1)(n-J_h(p))$ has at $x=\chi$ a nonzero jump $2\chi p_*(0+)$, from $p_*(x-\chi)$. Here $x+\chi>1$, the unshifted terms are continuous, and $p_*(0+)>.55$ by the S35 uniform positivity and analytic one-sided trace. Thus $g_\chi=\nabla G_\chi(p_*)\notin E$ as an a.e. class. Define $f=g_\chi-\operatorname{proj}_E g_\chi$. Then $f$ has zero mass, annihilates both pinned gradients, and $\langle g_\chi,f\rangle=\|f\|^2>0$. All functions entering this finite-dimensional projection are bounded BV (piecewise analytic on finitely many closed cells), so $f$ is bounded BV. This uses no numerical inversion and does not assume the two pinned gradients are independent.

**One witness for all added periods.** Choose $p_t=p_*+A t f$, with a fixed sufficiently large $A$. It has mass one and stays positive on small collars. The prescribed charge $\alpha_t=n(p_t)-J_h(p_t)$ remains strictly between zero and $F_t-C_t$; both margins at the star are positive. At $c_*$ the three pinned slacks differ from zero by $O(t^2)$, since the first-order variations vanish. On the free collar $|G_*(\chi+d)|\le Kd$, $0\le d\le t$. For the fixed $p_*,f$ the translated inner products are continuous in $j$, hence $\langle\nabla G_j(p_*),f\rangle\ge\|f\|^2/2$ there. The second-order remainder is uniformly $O(A^2t^2)$, as the operators are bounded. Choosing $A>2(K+1)/\|f\|^2$ gives $G_j(p_t)\ge0$ throughout $[\chi,\chi+t]$ for all sufficiently small $t$, and exactly zero at $\chi$ if $t=0$. Every such free slack is at least $-K't^2$. Since $p_t$ is uniformly bounded BV after zero extension, $|J_j(p_t)-J_a(p_t)|\le K''|j-a|$ on the pinned collars (shift the density in $L^1$ against its sup norm). Thus all pinned and added slacks at $c_*$ exceed $-K'''(t^2+u+v)$. Replace $c_*$ by $(1-\eta)c_*$, with $\eta=O(t^2+u+v)$: slacks are affine in $c$ and at zero have a common uniformly positive value $F_t-C_t-\alpha_t$. A single such reduction works for the entire extra family and costs $O(t^2+u+v)$. The zero case uses the unperturbed star. This proves the matching upper bound.


## Exact leading coefficient at the free crossing

Use S36/S37 notation, keep $q=p_*$, $a_*=\alpha_*$, $c=c_*$, $m=1-c$, $\lambda=\lambda_*$, $Q=K+T_{m,\lambda}$, and $B=(F(q)-C(q)-a_*)/c>0$. Thus every base slack at the optimum increases by $B\,\delta$ to first order when $c$ is reduced by $\delta$. Prescribe the charge $\alpha(p)=n(p)-J_h(p)$. Write $P_i(p)=S_i(p,\alpha(p),c)$ for $i=1,h,s$, so $P_1=P_h$. Let $W$ be the subspace orthogonal to $1,\nabla P_1(q),\nabla P_s(q)$; let $\Pi$ be its real orthogonal projection. Write $g=\nabla_p[J_\chi(p)-n(p)+(1/\chi-1)\alpha(p)]_{p=q}$, and $a=-G_*'(\chi)>0$. This derivative exists: the S35 sheetwise analytic correlation has no endpoint-difference breakpoint anywhere in the S36 crossing bracket, and S36's signed derivative bounds apply on both sides. Define
$$
D=\langle\Pi g, ((\Pi Q)|_W)^{-1}\Pi g\rangle .
$$
This is finite and strictly positive by coercivity and the shifted jump of S37. Then for a single free test approaching from the forbidden side,
$$
\lim_{t\downarrow0}\frac{V(L\cup\{\chi+t\})-V(L)}{t^2}
 =\frac{2a^2}{c^2 B D}.
$$
The same leading constant holds imposing *any* nonempty subset of $[\chi,\chi+t]$ with supremum $\chi+t$, not just the single worst test. The gap vanishes for periods on the already admitted side. This refines S37's two-sided constant bounds at the free crossing only. It does not give a linear coefficient at either pinned endpoint.

**Rank and balance of the active constraints.** On the mean-zero space the gradients of $P_1,P_s$ span exactly one dimension. The positive weights of S37's exact identity, evaluated at $m,\lambda$, imply $(W_1+W_h)\nabla P_1+W_s\nabla P_s=0$ after mass projection, since the signed dual form is stationary. If both gradients vanished on this space then $q$ would minimize *both* necessary forms $A_m,B_m$ after mixing: $-A_m=P_1$ and $-B_m=wP_h+(1-w)P_s$ for the prescribed charge. All convex combinations in the S35 chart would have the same stationary minimizer by coercivity, of value zero. But both side minima at $m$ are strictly negative by the S35 four-corner certificate. This proves nonzero projected gradients and opposite signs. Hence a bounded, zero-mean direction $z$ can be selected with $(P_1'-P_s')z\ne0$; for example use the mean-zero projection of their bounded gradient difference. Its admissible first-order variations can compensate any second-order difference between the pinned slacks.

**Lower semicontinuity bound.** Take any sequence $t_k\downarrow0$ and feasible triples within $o(t_k^2)$ of the perturbed infimum. S37 supplies $0\le\delta_k=c-c_k=O(t_k^2)$, $f_k=(p_k-q)/t_k$ bounded in $L^2$, and every pinned slack $O(t_k^2)$. The exact difference of half and unit first gives $\alpha_k=\alpha(p_k)+O(t_k^2)$. Replacing the charges by these prescribed ones changes bounded-period slacks only by $O(t_k^2)$. Expanding the fixed quadratic $P_i$ yields $\langle\nabla P_i,f_k\rangle=O(t_k)$; pass to a weak subsequence $f_k\rightharpoonup f\in W$. For each $k$ the constraints extend to the closure of any collection of extra periods, by fixed-density strong translation continuity. In particular $\chi+t_k$ passes. Subtract the unit slack (itself $O(t_k^2)$) and divide by $c_k t_k$; strong continuity $D_{\chi+t_k}q\to D_\chi q$ and boundedness of $f_k$ show $\langle g,f\rangle\ge a$. Operator-norm continuity of varying translations is not assumed.

At $c$, the starred dual energy at $p_k$ equals $t_k^2\langle f_k,Q f_k\rangle$ exactly by stationarity. Move to $c_k$. For fixed $\lambda$, $Y_{1-c',\lambda}(p_k)$ is affine in $c'$, with derivative converging to the one at $q,c$ since $p_k\to q$ strongly. Its sign and size there follow by differentiating the positive weighted slack identity at fixed $q,a_*$: each slack is zero and its derivative w.r.t. $c'$ is $-B$, so $\partial_{c'}Y=B$. Feasibility at $c_k$ now implies
$$
(B+o(1))\delta_k/t_k^2\ \ge\ \langle f_k,Q f_k\rangle .
$$
On the mass-zero space the compressed $Q$ is coercive, so its quadratic form is weakly lower semicontinuous (no positivity on the whole ambient space is required). The minimum over $f\in W,\langle g,f\rangle\ge a$ is $a^2/D$ by Cauchy–Schwarz in the compressed energy norm, with equality at $a((\Pi Q)|_W)^{-1}\Pi g/D$. This proves the claimed liminf in the $c$ variable.

**Recovery witness with matched pinned slacks.** For any $\eta>0$ choose bounded $f\in W$ with $\langle g,f\rangle>a$ and energy within $\eta$ of $a^2/D$. Take bounded approximants in $L^2$, project off the bounded finite-dimensional normals to retain boundedness and exact tangent constraints, and enlarge by a factor tending to one. For each small $t$, propose
$$
p_t=q+t f+t^2 k z,\qquad \alpha_t=\alpha(p_t),\qquad c_t=c-r t^2 ,
$$
where $r>\langle f,Q f\rangle/B$. Positivity and the strict charge range persist because the corrections are bounded and $q$ is uniformly positive. At $c$ the two distinct pinned slacks have zero constant and first-order terms; their second-order coefficients are the respective quadratic parts at $f$ plus $kP_i'z$. At $c_t$ both gain $Br$ in these coefficients. Choose the unique finite $k$ equalizing their two coefficients (the denominator is nonzero by the rank fact above). The prescribed charge keeps the half and unit slacks equal even when $c$ varies. The weighted average of all three second-order coefficients is $Br-\langle f,Qf\rangle>0$ by the dual identity and $P_i(q)=0$, so all three are positive for sufficiently small $t$. No exact higher-order nonlinear solve is needed.

Uniformly for $0\le d\le t$, differentiability of $G_*$ and strong continuity on fixed vectors give
$$
G_{\chi+d}(p_t)=-a d+t\langle g,f\rangle+o(t),
$$
where $G_j(p)=J_j(p)-n(p)+(1/j-1)\alpha(p)$. Since $\langle g,f\rangle>a$, all these differences from unit slack are positive for small $t$; the same triple works for the entire extra interval. First let $r\downarrow \langle f,Qf\rangle/B$, then $\eta\downarrow0$. Finally $2/c_t-2/c=2\delta/(cc_t)$ transfers the coefficient to $V$. Neither the attainment of a perturbed optimum nor compactness of the moving folds is needed.


## Independent checks and scope

For a coarse rigorous scale check, the spectrum of $D_j$ for $1/2\le j<1$ is contained in $\{0,j,2j\}$: split the interval into one- or two-element fold fibres. Thus $\|I-D_j\|\le1$. With the S36 bound $n<1.048$ and gap .039 we obtain $D\le4n/(.039\chi^2)<207$. Since $B=(F-C-\alpha_*)/c\le 2/c$, $c<.85$, and the transferred slope lower bound is $a>.2088-.006$, the exact free coefficient exceeds .00023. Neither this very conservative inequality nor the finite checks below estimate the leading coefficient numerically.

The bundled checks replay the dual slack identities and verify the tangent reduction independently by exact finite-dimensional constrained systems with redundant pinned normals, non-diagonal coercive Hessians and distinct recovery curvatures. They check the jump location and the upstream endpoint sign margins, not sampling an unknown optimizer. The analytic passage to a moving period uses strong continuity on fixed vectors, not continuity of translations in operator norm. No change to the RH-conditional [arithmetic bound](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.72) or global all-period optimum is claimed. AI-assisted research draft, not externally peer reviewed.
