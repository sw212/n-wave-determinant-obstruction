---
title: "Opposite charge slopes and individually necessary lattice periods"
subtitle: "S30 and S31 | A six-test Parseval relaxation"
date: "2 January 2027"
geometry: margin=0.85in
---

Adding a lattice period can change which other periods matter. In a one-charge sampling relaxation, set $h=1/2$, $r=.840$, $q=.842$, $d=\pi^2/12$, $s=.920$, and $L=\{1,h,s\}$. Our results are
$$
\begin{aligned}
2.3737355375204 &< V(\{1,h,r,q,s\})\le V(\{1,h,d,r,q,s\})<2.376099,\\
2.3735432401013 &< V(L)<2.3735432401017,\\
V(L\cup\{j\})&\ge 2.3735432541858\qquad (.800\le j\le .842).
\end{aligned}
$$
In the last line each $j$ is added separately. The whole interval $[.800,.825]$ was jointly redundant for a *different* base $\{1,h,r\}$ in [S28/S29](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.87). The third line reverses that conclusion when $.920$ replaces $.840$. It does not assert that every point of the interval is essential once the others are imposed. The rational four-period system without $s$ costs less than $2.37332511586305$ by S29; both that system and $L$ thus cost strictly less than their union. All results concern a relaxation. Neither a sharper zeta-zero slope nor an all-period extremizer follows.

## One charge, two directions

Extend a real $p\ge0$ in $L^2[0,1]$ by zero and require $\int p=1$. Put $K(x,y)=|x-y|$, $C(p)=\langle p,Kp\rangle$, $n=\|p\|^2$, $F=3-n$, and require $F>C(p)$. For period $j$, the folded norm is $J_j=j\int_0^j|\sum_k p(u+kj)|^2\,du$. For a single nonnegative charge $\alpha=2\pi\Gamma$ and intercept $a'<2$, write $c=(F-C-\alpha)/(2-a')>0$. Define $V(S)$ to be the infimum of $2/c$ under all the bounds $a'\le J_j-1+\alpha/j$ for $j\in S$. At fixed $p,\alpha$ these say exactly
$$c(3-J_j-\alpha/j)\le F-C-\alpha,\qquad 0\le\alpha<F-C.$$
These inequalities persist if $c$ decreases: when the coefficient of $c$ is negative, the right side is already positive. Conversely the intercept is recovered by $a'=2-(F-C-\alpha)/c$.

At period one $J_1=n$. Since $C>0$, feasibility implies $c<1$, and the unit test bounds $\alpha\le F-C/(1-c)$. For $1/2\le j<c$, the coefficient $c/j-1$ of the charge on the right of $c(3-J_j)\le F-C+(c/j-1)\alpha$ is positive. Substituting its upper bound therefore gives
$$C\le\mu B_j,\qquad \mu=1-c,\qquad B_j=3-(1+j)n+\frac{2j^2}{1-j}\int p(x)p(x+j)\,dx.$$
This substitution is *not* valid for $s>c$. Instead average the $h$ and $s$ inequalities with weights $w=(1-c/s)/(c/h-c/s)$ and $1-w$. Their charge coefficients cancel for $h<c<s$. The resulting necessary inequality is $C+n-3+c(3-wJ_h-(1-w)J_s)\le0$.

Let $U_j f(x)=f(x+j)$ with zero extension, $D_j=j(I+U_j+U_j^*)$ and $A_j=(1+j)I-j^2(U_j+U_j^*)/(1-j)$. Here $J_j=\langle p,D_jp\rangle$ and $B_j=3-\langle p,A_jp\rangle$. Write $A$ for a convex combination of small-period $A_j$'s. Mixing their necessary inequalities and the canceled inequality with weights $1-\lambda,\lambda$ gives
$$Y_\mu(p)=C(p)+\langle p,T_\mu p\rangle-3\mu\le0,\quad
T_\mu=(1-\lambda)\mu A+\lambda[I-c(wD_h+(1-w)D_s)].$$

## Why a finite trial excludes signed functions off the grid

For a mean-zero signed $f$, $C(f)=-2\int_0^1|\int_0^x f(t)\,dt|^2dx$. The cosine expansion gives eigenvalues $-2/(k\pi)^2$ of the compressed quadratic form, $k\ge1$. With $a_0=1/(2\pi^2)$ and $\phi(x)=\sqrt2\cos(\pi x)$,
$$C(f)\ge-a_0\|f\|^2-3a_0|\langle\phi,f\rangle|^2.$$
For a trial $p_0$ of mass one put $Z=(I-P_{\rm const})(K+T_\mu)p_0$. If $C(f)+\langle f,T_\mu f\rangle\ge g\|f\|^2$ for all such $f$, expansion and completion of the square give
$$Y_\mu(p_0+f)\ge Y_\mu(p_0)+2\langle Z,f\rangle+g\|f\|^2\ge Y_\mu(p_0)-\|Z\|^2/g.$$
We certify $g$ on the signed continuum; the polynomial trial is used only for the surplus and residual.

## S30: a six-period lower bound and feasible upper witness

Take $\mu=.15744615674871$, $\lambda=.0478$ and choose $A$ with weights $.0032914545559253$ at $r$, $.1004954921208200$ at $q$ and the remaining weight at $h$. At $\mu_0=.157300453009052$ the signed gap for $C+\mu_0 A$ exceeds $.04783$ by S29's two/four-sheet certificate. Since the shifted end segments are disjoint, $\|U_j+U_j^*\|=1$ here, $\|A\|<7$ and $\|D_j\|\le2j$. The signed gap after mixing is at least
$$g=(1-\lambda)(.04783-7|\mu-\mu_0|)
+\lambda[1-.203-2c(wh+(1-w)s)]>.0122667,$$
where $2/\pi^2<.203$ bounds the distance term in the second form.

Normalize the 500 integer quadratics in `s30polys.txt` on consecutive equal cells (powers of the local unit coordinate). All cells are positive. Exact rational integration gives $\|Z\|^2<9.564\times10^{-21}$ and $Y_\mu(p_0)>3.63078\times10^{-14}$. The signed global surplus exceeds $3.63071\times10^{-14}$. This excludes that target and every larger $c$. The strict rounded lower bound in the first display follows because $2/(1-\mu)>2.3737355375204$. It already holds without $d$.

For the upper witness keep the same density and choose one charge $\alpha=n-J_h=.02918866389059666\ldots$. At $c_u=2/2.376099$ the minimum of the *six original* slacks $F-C-\alpha-c_u(3-J_j-\alpha/j)$ exceeds $1.43\times10^{-7}$. Also $n+C<3$ and $0<\alpha<F-C$. Thus a slightly larger $c_u$ is feasible. For the irrational shift use $d_0=.822467033424113$ with $|d-d_0|<10^{-15}$ from Machin's formula and alternating arctangent tails. For the zero-extended trial, $|R_d-R_{d_0}|\le\|p_0\|_\infty\,{\rm TV}(p_0)|d-d_0|$, where $R_j=\int p_0(x)p_0(x+j)\,dx$ and variation includes endpoint jumps. This justifies the irrational test without assuming alignment of the cells.

## S31: a sharply bracketed base triple

Now take $A=A_h$, $\lambda=.14279053238086$ and $\mu_- = .15737789554043$. The shifts $h$ and $s$ partition $[0,1]$, up to endpoints, into translates of the offsets $(0,h,s-h,s)$ over $0<u<1-s$ and $(0,h)$ over $1-s<u<s-h$. For $M=T_{\mu_-}-(.04+a_0)I$ the diagonal is $(1-\lambda)3\mu_-/2+\lambda[1-c(wh+(1-w)s)]-.04-a_0$. On a half-edge the entry is $-(1-\lambda)\mu_-/2-\lambda cwh$; on an $s$-edge it is $-\lambda c(1-w)s$. The four leading minors of the four-sheet matrix exceed $.14932,.016816,.00251098,.00006605$; the two-sheet matrix is its leading block. Thus $M>0$. Cofactor inversion gives $3a_0\langle\phi,M^{-1}\phi\rangle<.757$. Explicitly the integrated product on a base interval $[a,b]$ at offsets $o_i,o_j$ is
$$(b-a)\cos(\pi(o_i-o_j))+
\left.\frac{\sin(\pi(2u+o_i+o_j))}{2\pi}\right|_{a}^{b}.$$
Multiplying these integrals by the inverse entries and summing over both blocks gives the displayed bound. The checker uses rational intervals, Machin's formula and trigonometric Taylor remainders. Weighted Cauchy--Schwarz in the $M$ norm and the signed cosine inequality now give $g=.04$.

Use the six degree-seven polynomials in `s31polys.txt` over successive endpoints $0,1-s,s-h,h,h+1-s,s,1$. Normalize by exact mass. The Bernstein coefficients on each cell are positive; also $n<1.05$ and $n+C<3$. The squared residual is less than $6.356\times10^{-20}$. The lower trial surplus exceeds $7.83963\times10^{-14}$, leaving a signed global surplus above $7.83947\times10^{-14}$. At $\mu_+=.15737789554051$ the same trial and $\alpha=n-J_h=.045386606668293\ldots$ give all three original slacks larger than $7.28\times10^{-14}$, with $0<\alpha<F-C$. This proves both sides of the base-triple bracket.

## S31: every individual period in the band raises the infimum

Fix $\mu_t=\mu_++5\times10^{-9}$. The operator $T_\mu$ is affine in $\mu$ since $cw=(1-c/s)/(1/h-1/s)$. Its derivative has norm bounded by
$$M_1=2(1-\lambda)+\frac{\lambda(2h^2+2s^2)}{s-h}.$$
This uses $\|A_h\|\le2$ and $\|D_j\|\le2j$. If a density satisfies the triple at $c_t=1-\mu_t$, then $n<3$ and $Y_{\mu_t}(p)\le0$ imply $Y_{\mu_-}(p)\le(3+3M_1)(\mu_t-\mu_-)$. At distance $D=\|p-p_0\|$ its lower bound is $Y_{\mu_-}(p_0)-2\|Z\|D+.04D^2$. The quadratic without the positive trial term already exceeds the upper bound at $.0012$ and is increasing thereafter. Hence every such density has $D<.0012$.

For a new $j<c_t$ the necessary slack is $\mu_tB_j-C\ge0$. At the trial consider the numerator $Q(j)=(1-j)(\mu_t B_j-C)$. In the overlap integral $R_j$ the internal cuts on $[0,1-j]$ are $1-s$ and $s-j$. On $[.800,.840]$ these appear in that order; the zero-based cell pairs are $(0,4),(1,4),(1,5)$. On $[.840,.842]$ their order reverses and the pairs are $(0,4),(0,5),(1,5)$. Zero-length segments contribute zero. Each $Q$ is polynomial of degree at most seventeen: a product of two septics of total degree at most fourteen is integrated between affine endpoints, then multiplied by $j^2$. Its degree-seventeen Bernstein coefficients are below $-.0019204$ on the first piece and $-.0026022$ on the second. The convex-hull property bounds $Q$ on the full real intervals.

The change of $\mu_t B_j-C$ from $p_0$ to $p$ has magnitude at most $3[1+\mu_t(1+j+j^2/(1-j))]D<6D$ since $\|K\|\le1$ and $\|p\|+\|p_0\|<3$. Dividing the two negative Bernstein bounds by $1-j$ and applying the sharper unrounded Lipschitz bound leaves the slack below $-.00241$ throughout. This contradicts the added test for every single $j$ at $c_t$. Downward closure excludes larger $c$ too, and $2/c_t>2.3735432541858$. The comparison concerns strict separation of infima, not just failure of one candidate density.

## Reproduction and limits

In the verification directory run `python3 s30.py`, `python3 s31.py` and `python3 audit.py`. The standard-library audit constructs the folded norm on its own base, integrates exact rational polynomial coefficients, checks the signed residuals and upper slacks, and solves two direct eighteen-by-eighteen Bernstein systems instead of using Newton interpolation. For both pieces it checks the solution at a nineteenth distinct point. Optional NumPy/SciPy generators suggest trial coefficients; floating-point fits are not proof inputs. The previous continuum-gap certificate is reproduced in [S29](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.87).

The lower bound for the six-test method transfers to the all-period method by inclusion; the upper witness does not. Which periods are indispensable within the *full six-test* problem is not determined by the single-period comparisons. The [arithmetic upper bound under RH](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.72) remains $2.389446297372029\ldots$; the arithmetic lower bound remains 2. No zeta-zero configuration or N-wave dynamical solution is constructed. AI-assisted research draft; human peer review pending.
