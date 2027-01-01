---
title: "Joint bandwidth and erasure bounds for sampled zeta packets"
subtitle: "A double-exponential bandwidth law and a uniform cardinality regime"
date: "1 January 2027"
geometry: margin=0.85in
fontsize: 11pt
---

# Statement

Assume the classical Riemann hypothesis. Let $\Gamma$ be the set of distinct signed ordinates of all nontrivial Riemann zeta zeros, with their full multiplicities $m_t$. For $B\ge4$ use the angular convention $F(z)=\int_{-B}^B f(u)e^{izu}\,du$ with $f\in C^\infty_c(\mathbb R;\mathbb C)$ supported in $[-B,B]$. For $D\subset\Gamma$ let $E_D=\sum_{d\in D}m_d|F(d)|^2$ and $E_s=\sum_{t\notin D}m_t|F(t)|^2$ (all nodes are in $\Gamma$). Write $L_r(B)$ for the infimum of $E_s/(E_s+E_D)$ over $|D|\le r$ and positive total energy. Distinct signed sites, not mass, are charged. Rapid decay ensures convergence.

**Theorem.** For absolute constants $c,C>0$, all $B\ge4$, and integers $r\ge1$, put $R=r/\log(e+r)$. Then
$$
 c\max\{e^{cB},BR\}\ \le\ \log(1/L_r(B))\
 \le\ C B\max\{e^{CB},R\}.                                      \tag{1}
$$
In particular $\log(1/L_r(B))\asymp Br/\log(e+r)$ with absolute comparison constants in the entire range $4\le B\le c_0\log(e+r)$ for a sufficiently small absolute $c_0>0$ (and $r$ sufficiently large). For fixed $r\ge1$, $\log\log(1/L_r(B))=\Theta(B)$ as $B\to\infty$. The latter order holds also for any fixed nonempty target set: its lower example can concentrate on just one of its members. Constants in that lower example may depend on the target if it is prescribed. No leading constant, exact transition at $B\sim b\log r$, observation of simple zeros alone, or statement about a dynamical evolution is implied.

Relative to [2,3], this removes the bandwidth dependence from the fixed-bandwidth comparison on a growing range and saves one logarithm in the upper bound at fixed cardinality. A matching double-logarithmic lower example at a **single** target is essential to the latter conclusion.

# Averaging the mass in a narrow window

Let $\sigma=B+1$, $\delta=1/(1000\sigma)$, and $a=10/\delta$. Write $w(x)=\log(e+|x|)$. For any interval $I$ of length $L\ge\exp(C_0\sigma)$ and center $T$, put $W=\log(e+|T|+L)$. All constants below are absolute; choose $C_0$ large enough for each specified inequality. We claim that, except for a set of centers of measure at most $L/8$ in $I$, the closed $\delta$-window around $x$ has mass at least $c\delta W$ and $w(x)\asymp W$. The error is measured in each translated interval, not over a global initial segment.

Set $\phi(v)=(1-v^2/25)\operatorname{sinc}^4 v$, $\operatorname{sinc}v=\sin(v)/v$, and $h_x(t)=\phi(a(t-x))$. This real-axis minorant is at most the indicator of the window: inside it $\phi\le1$, and outside $|a(t-x)|>5$. Its integral $b=\int\phi(v)dv$ is strictly positive. For example $\int\operatorname{sinc}^4 v\,dv=2\pi/3$ by the triangular Fourier transform of $\operatorname{sinc}^2$, and $\int v^2\operatorname{sinc}^4 v\,dv=\pi/2$ by writing $\sin^4 v=[4(1-\cos 2v)-(1-\cos4v)]/8$. Thus $b=97\pi/150$. This integrable minorant has angular Fourier support $[-4,4]$ (four unit boxes convolved; multiplication by $v^2$ differentiates the transform distributionally, without enlarging support). Its absolute value is $O((1+v^2)^{-1})$ on the real axis.

The translated explicit formula [1, Lemma 4] applies: the test is entire and decays quadratically on fixed horizontal strips. Under RH its zero sum $Z(x)=\sum m_t h_x(t)$ is a lower bound for window mass. We have
$$
 Z(x)=\frac{b}{2\pi a}w(x)+O(1/a)+P(x)+U(x),
 \qquad \int_I (|P(x)|^2+|U(x)|^2)\,dx\ll L.                   \tag{2}
$$
Indeed the real gamma-factor density including its constant is $w(t)/(2\pi)+O(1)$ by Stirling and continuity near zero. The convolution error uses $|w(x+y)-w(x)|\le \log(1+|y|)$ and $\int|\phi(v)|(1+\log(1+|v|))dv<\infty$. The pole sum $U(x)=h_x(i/2)+h_x(-i/2)$ is $O(e^{2a}/[a^2(1+x^2)])$: the numerator sine fourth power is at most $e^{2a}$, and $|{-x\pm i/2}|^2=x^2+1/4$. Its squared integral on the line is $O(e^{4a}/a^4)\ll L$. The prime term $P$ is a constant multiple of the real part of a translated Dirichlet polynomial of length $Y=e^{4a}$ with coefficients bounded by $C\Lambda(n)/(a\sqrt n)$; this follows by scaling the bounded Fourier transform of $\phi$. Chebyshev's bound gives $\sum_{n\le Y}\Lambda(n)^2/n\ll(\log Y)^2$ by dyadic summation. The coefficient square sum is thus $O(1)$. Integrating each off-diagonal exponential costs at most $2Y$ because $|\log(n/m)|\ge1/Y$ for distinct indices. Cauchy--Schwarz bounds the full integral by $(L+2Y^2)$ times the coefficient square sum. Choose $C_0$ so $Y^2\le L$; this works for every translate.

Discard $|x|\le\sqrt L$, of length at most $2\sqrt L$. At other points of $I$, $w(x)\asymp W$ (split at $|T|=2L$). Since $W/a\ge\log L/a$ can be made arbitrarily large by the absolute choice of $C_0$, Chebyshev applied to (2) loses at most $C L(a/W)^2$ centers to errors above $b w(x)/(4\pi a)$. Incorporating $O(1/a)$ and the discarded central set proves the claim. It does **not** give a lower bound for every narrow window.

# Deletion and interpolation

Use the translated second moment from [3, eq. (1)]: $\sum_{t\in\Gamma\cap J}m_t^2\ll L W^2/\log L$ for $J=I+[-1,1]$ (its length is $L+2$). The constant is absolute and independent of bandwidth. For the mass $M_D(x)$ of erased sites in the $\delta$-window, Fubini and Cauchy--Schwarz give
$$
 \int_I M_D(x)\,dx\le\delta\sum_{d\in D\cap J}m_d
 \ll\delta W\sqrt{rL/\log L}.
$$
Hence depletion by more than half of $c\delta W$ costs at most $C\sqrt{rL/\log L}$ centers in Lebesgue measure. Take $L=\max\{e^{C_0\sigma},A r/\log(e+r)\}$, with $A$ sufficiently large. Then $L\log L\ge C_1 r$ with $C_1$ as large as required, also for bounded $r$ by the exponential term. Lose at most another $L/8$ to depletion, and ignore centers within $\delta$ of the ends. Good centers still occupy at least $L/2$. Greedily choose a maximal $2\delta$-separated subset: radius-$2\delta$ intervals cover the good set, hence there are at least $L/(8\delta)$ centers. Choose one survivor per corresponding window with $|F(s)|^2\le C E_s/(\delta W)$ by weighted averaging. The nodes lie in $I$, are at least $\delta$ apart, and satisfy $w(s)|F(s)|^2\ll \sigma E_s$.

For any $d\in D$, set $G(t)=F(t)\operatorname{sinc}(t-d)$; its type is at most $\sigma$ and $w(d)|\operatorname{sinc}(t-d)|^2\ll w(t)$. Place $I$ around a real maximum $x_*$ of $|G|=M$ (the zero function is harmless; the product tends to zero at infinity). As in [3], rotate $G$ and take its real part $g$ on the line, so $g(x_*)=M$. The conjugate-reflected entire extension satisfies $|g(x+iy)|\le M e^{\sigma|y|}$ by the bounded entire type estimate; hence $|g^{(n)}(t)|/n!\le M(e\sigma/n)^n$. Choose $n=\lceil4e\sigma L\rceil$ sorted nodes among the $L/(8\delta)$ available. Their real Lagrange remainder at $x_*$ is at most $M 4^{-n}$. The absolute interpolation coefficient sum is bounded by $(2L/\delta)^{n-1}/(n-1)!\le e^{C\sigma L}$, since $\delta^{-1}=1000\sigma$. These estimates also give the bound directly when $x_*$ is a node. At each node $|G(s)|\ll\sqrt{\sigma E_s/w(d)}$, so absorption of the remainder gives $w(d)|F(d)|^2\ll \sigma e^{C\sigma L}E_s$. The unit interval zero count gives $m_d\ll w(d)$ uniformly. Summation over $D$ proves the upper bound (1); $\log(1+r\sigma)\ll\sigma L$. This proof does not treat $B$ as fixed in any implied estimate.

# Concentration at one prescribed ordinate

Fix an actual ordinate $d$; for uniform constants in (1) choose the least positive ordinate. Let $T\ge2$ and let $A_T$ contain the other distinct sites at distance at most $T$ from $d$. Riemann--von Mangoldt gives $N_d(s)=|A_s|\ll_d s\log(e+s)$ for $s\ge1$. There is a punctured gap of positive radius at this fixed site, by discreteness. Consequently
$$
 |A_T|\ll_d T\log(e+T),\qquad
 \sum_{u\in A_T}\log(T/|u-d|)=\int_0^T N_d(s)\,ds/s\ll_d T\log(e+T).
$$
The finite portion below 1 is absorbed in the constant. Form the finite trigonometric product $P_T(t)=\prod_{u\in A_T}\sin((t-u)/T)$. It is bounded by 1 on the line, vanishes on $A_T$, and has type at most $|A_T|/T$. Since $|\sin v|\ge(\sin1)|v|$ for $|v|\le1$, the normalized product $P_T/P_T(d)$ has supremum at most $\exp(C_d T\log(e+T))$. This aggregate estimate avoids paying $\log T$ separately at every site.

Take $T=\exp(\eta B)$ with a sufficiently small constant $\eta>0$ depending only on the chosen site. Then for all sufficiently large $B$ the product uses less than $B/4$ of type. Set $k=\lfloor BT/16\rfloor$ and let $U$ be the transform of a nonnegative smooth unit-integral bump supported in $[-B/4,B/4]$. The admissible packet
$$
 F(t)=U(t-d)\frac{P_T(t)}{P_T(d)}
             \operatorname{sinc}\!\left(\frac{B(t-d)}{2k}\right)^k
$$
has $F(d)=1$. Its profile is smooth with support in $[-B,B]$: multiplication by the sine factors gives a finite sum of translates, and the sinc factors convolve the smooth bump with boxes of total half-width $B/2$. Only the tails $|t-d|>T$ survive for $D=\{d\}$. In dyadic shell $2^j T\le|t-d|<2^{j+1}T$ the squared sinc factor is at most $8^{-2k}2^{-2kj}$, and the mass is $O_d(2^j T(\log(e+T)+j))$. Thus
$$
 E_s\ll_d T\log(e+T)\exp(2C_dT\log(e+T))8^{-2k}\le e^{-cBT}
$$
after shrinking $\eta$ and then taking $B$ large. With total energy at least one, this proves $\log(1/L_{\{d\}}(B))\ge cB e^{\eta B}$, and the same for any fixed set containing $d$. It uses no multiplicity bound on individual near sites. Finally [2] gives the separate $\gg BR$ lower bound by deleting all sites in a central interval. That example holds uniformly for sufficiently large $r$ and all $B\ge4$. For bounded parameters adjust constants: any single admissible bump modulated to equal one at $d$ has positive removed energy and finite total energy at $B=4$, and $\log(1/L_r(B))$ is nondecreasing in both parameters. This proves (1).

# Remaining question

For a fixed target, determine the lower and upper limiting slopes of $\log\log(1/L_{\{d\}}(B))/B$, or show they coincide. Our elementary minorant, prime polynomial truncation and sine product give different constants; they do not justify a numerical slope. The crossover for $r=\exp(\beta B)$ at intermediate fixed $\beta$ is also unresolved on the single-logarithmic scale.

# References

1. E. Carneiro, V. Chandee and M. B. Milinovich, [*A note on the zeros of zeta and L-functions*](https://arxiv.org/pdf/1503.00955), Lemma 4 (translated explicit formula), §1 (zero count).
2. [*Packet leakage after moving erasures on the zeta spectrum*](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.64), cardinality converse.
3. [*How many distinct zeta ordinates can a packet lose?*](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.66), uniform multiplicity second moment and localized interpolation. All conclusions here are conditional research results, not external peer review.
