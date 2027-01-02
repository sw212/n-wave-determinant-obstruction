---
title: "Three lattice periods with one gap charge"
subtitle: "D31-S26/S27 | A certified method bound"
date: "2 January 2027"
geometry: margin=0.85in
---

The periods are $1,d=\pi^2/12,1/2$. Under [S14](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.74)’s nonnegative unit-mass $L^2$ generator and $n+C<3$ conditions, the infimum of $2/c$ for the three necessary upper-bounded Parseval sums with one common gap charge lies between 2.37293523051837 and 2.37293523051849. It is not a two-sided estimate for the actual all-site certificate optimum: only the lower side transfers. No zeta-slope bound changes.

## The half-period separates the two-period optimum

In the [two-period result](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.85), both tests are tight at a positive unit-mass density. Let $\Pi$ be the orthogonal projection onto functions changing sign under the swap of the half intervals. At the two-period optimizer $p_*$, directed integration gives $0.04833830<\|\Pi p_*\|^2<0.05203923$; a separate physical-space Legendre solve gives 0.0501688251. At common charge the unit and half tests imply $F(1-c)\ge C+(1-c)\|\Pi p\|^2$, excluding the two-period equality witness. More quantitatively the signed Hessian gap at the S25 balancing weight is at least $g_0=.00027$ by positivity at $\mu=.1540$ and the shift to $\mu_*>.15427$. The additional term at this weight is at least $k_0\|\Pi p\|^2$ with $k_0=.010$: the unit-test weight exceeds .0732158 and $1-c\ge\pi^2/72$ by S19. Completing squares gives $g_0\|p-p_*\|^2+k_0\|\Pi p\|^2\ge g_0 k_0\|\Pi p_*\|^2/(g_0+k_0)$. With $F\le2$ this gives $2/c>2.36486356202719$ (and $c\le d$ is immediate). The sharper result below does not rely on that perturbation bound.

## Eliminate the common charge

Translate the generator to $[0,1]$. It is a nonnegative real $L^2$ density of mass one. Write
$$
 n=\|p\|_2^2,\quad C=\iint |x-y|p(x)p(y)\,dx\,dy,\quad F=3-n,\quad
 J_s=s\int_0^s\left|\sum_jp(u+js)\right|^2du ,
$$
using zero extension and $n+C<3$. The [original affine-window certificate](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.74) has total gap charge $\Gamma\ge0$, intercept $a'<2$, and $c=(F-C-2\pi\Gamma)/(2-a')>0$. At equally spaced sites of separation $2\pi/s$, the pair budgets and Parseval imply $a'\le J_s-1+2\pi\Gamma/s$. The relaxation imposes just those inequalities for $s=1,d,1/2$, where $d=\pi^2/12$.

Put $U=1-C/F$ and $z=2\pi\Gamma/F$. Positivity of $c$ gives $0\le z<U<1$. The unit test $c(1-z)\le U-z$ gives $c\le U<1$ and $z\le(U-c)/(1-c)$. For $c>d$ the other tests are
$$
 c(3-J_s)/F\le U+(c/s-1)z,\qquad s=d,1/2 .
$$
Both right sides are maximal at the same largest allowable $z$. Substitution gives $(1-c)B_s\ge C$, where $B_s=F-s(n-J_s)/(1-s)$. Conversely, given $c\le U$ and the two displayed tests after substitution, choose $z=(U-c)/(1-c)$ and $a'=2-F(U-z)/c$. They meet all the constraints. In fact $J_{1/2}\le n$ by Cauchy--Schwarz on the two halves, so its test already gives $c\le U$. The feasible branch has $B_s>0$. For $c\le d$ the method output $2/c$ already exceeds the claimed upper endpoint. Writing $R_s=\int p(x)p(x+s)\,dx$ and $h=1/2$ gives
$$ B_h=3-\tfrac32 n+R_h,\qquad B_d=3-(1+d)n+2d^2R_d/(1-d). $$

## Coercivity on the signed continuum

For $B=(1-\beta)B_h+\beta B_d$ write $C-\mu B=C+\langle p,Tp\rangle-3\mu$. The half shifts pair opposite halves. Put $b=d-1/2$, $e=1-d$. At $0<u<e$, the four points with offsets $0,1/2,b,d$ form a component for the two shifts; at $e<u<b$ there are only offsets $0,1/2$. This partitions the interval up to endpoints because $0<e<b<1/2$ and $b+e=1/2$. On each component $T$ has diagonal $\mu[(1-\beta)3/2+\beta(1+d)]$, half-edge entries $-\mu(1-\beta)/2$, and on the sole $d$-edge entries $-\mu\beta d^2/(1-d)$.

Set $a_0=1/(2\pi^2)$, $\phi=\sqrt2\cos(\pi x)$, $g=1/20$, and $M=T-(a_0+g)I$. For mean-zero real $f$, integration by parts gives $C(f)=-2\int_0^1|\int_0^x f|^2dx$. The Neumann cosine basis gives eigenvalues $-2/(j\pi)^2$ of this form, $j\ge1$. Consequently $C(f)\ge-a_0\|f\|^2-3a_0|\langle f,\phi\rangle|^2$. If $M>0$ and $3a_0\langle\phi,M^{-1}\phi\rangle\le1$, weighted Cauchy--Schwarz yields $C(f)+\langle f,Tf\rangle\ge g\|f\|^2$. This applies on all signed mean-zero directions, without assuming even symmetry.

Throughout $0.1133\le\beta\le0.1134$, $0.15715\le\mu\le0.15718$, the four leading principal minors of the four-point $M$ exceed $.14078,.01496,.002106,.0001320$; the two-point matrix shares its leading $2\times2$ block. For offsets $o_i,o_j$ the integral of the mode product over any base interval $[l,r]$ equals
$$ (r-l)\cos(\pi(o_i-o_j))+\left[\frac{\sin(\pi(2u+o_i+o_j))}{2\pi}\right]_{u=l}^{r} . $$
Computing $M^{-1}$ by cofactors and summing these integrals puts $3a_0\langle\phi,M^{-1}\phi\rangle$ in $(.7134,.7713)$.

## Rational certificate

Fix $\beta=.1133483188718$. The checker specifies six quintics by integer monomial coefficient arrays in a unit local coordinate, with common raw scale $10^{-12}$. Their cells have endpoints $0,e,b,1/2,1/2+e,d,1$. Divide by their total mass to get $p_0$. On each unit interval the constant term plus the sum of all negative higher coefficients is positive. Integral enclosures verify $n+C<3$ and $B_h,B_d>0$.

For $V(x)=\int|x-y|p_0(y)\,dy$, the initial data $V(0)=\int y p_0(y)\,dy$, $V'(0)=-1$ and $V''=2p_0$ give a polynomial on each cell by propagation. The half-shift pairs cells whose indices differ by three; the $d$-shift pairs only the first and last. Paired cells have equal lengths and use the same local coordinate. All scalar products are polynomial integrals with rigorously enclosed coefficients. The checker uses rational outward arithmetic, Machin's formula and explicit Taylor remainder bounds.

At $\mu_-=.15716199318129$, put $Y_0=C(p_0)-\mu_-B(p_0)$ and $Z=V+Tp_0-\int(V+Tp_0)$. For any other mass-one $p=p_0+f$ the mixed surplus is bounded below by
$$ Y_0+2\langle Z,f\rangle+g\|f\|^2\ \ge\ Y_0-\|Z\|^2/g. $$
The checker gives $\|Z\|^2<2.449\times10^{-17}$ and $Y_0-\|Z\|^2/g>2.39\times10^{-14}$. Since both feasible $B_s$ are positive, mixing their inequalities implies $1-c\ge\mu_-$ for every feasible trial. At $\mu_+=.15716199318133$, both $C(p_0)-\mu_+B_s(p_0)$ are less than $-4.95\times10^{-14}$. Take $c=1-\mu_+>d$ and the explicit common charge and intercept above. This is feasible for all three relaxed tests. Applying $2/(1-\mu)$ to the two endpoints proves the enclosure. We do not assert existence of an exact extremizer or an exact maximizing mixture.

## Independent checks and remaining question

A separate Gauss integration of the folded physical density gives $n=1.040054978283$, $C=0.302322897628$, $J_{1/2}=1.003748690769$ and $J_d=1.032218113502$. It obtains C from $2\int A(1-A)$, with A the cumulative mass, rather than evaluating the propagated potential. Solving the sheet systems against the first Neumann mode directly gives the rank-one ratio 0.742350022482 at the lower probe. These constitute numerical cross-checks, not outward enclosures. The accompanying rational checker verifies both endpoints, signed coercivity and trial admissibility without numerical optimization.

An additional period can still rule out the near-optimal witness. No realization by a finite set of pair weights is asserted. The lower bound 2 and the RH-conditional upper bound 2.389446297372029… on the actual arithmetic double-logarithmic slope remain unchanged. AI-assisted research draft; not externally peer reviewed.
