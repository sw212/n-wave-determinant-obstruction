---
title: "Packet leakage after moving erasures on the zeta spectrum"
subtitle: "Uniformity in height, multiplicity and target cardinality"
date: "1 January 2027"
geometry: margin=0.9in
fontsize: 11pt
---

# Statement

A packet may select the zeros on which it is to concentrate *after* the packet is chosen. Can moving those zeros to large height, where multiplicities need not be bounded, circumvent a fixed-bandwidth leakage floor? For the complete scalar zeta spectrum the answer is no, conditionally on the classical Riemann hypothesis (RH). At fixed bandwidth we also determine how the triple logarithm of the best inverse leakage grows when the number of selected ordinates tends to infinity.

Assume RH. Let $\Lambda\subset\mathbb R$ be the distinct signed ordinates of all nontrivial Riemann zeta zeros, and let $m_t$ be the multiplicity at $t$. Each signed ordinate occurs once in our sums with its full weight. For $B\ge4$ let
$$
 F(z)=\int_{-B}^{B} f(u)e^{izu}\,du,\qquad
 f\in C^\infty_c(\mathbb R;\mathbb C),\quad
 \operatorname{supp}f\subset[-B,B].
$$
Here $B$ is a half-width, in angular frequency for the entire function $F$. For a finite set $D\subset\Lambda$ define $E_0=\sum_{t\notin D}m_t|F(t)|^2$ and $E_D=\sum_{d\in D}m_d|F(d)|^2$, with all samples taken in $\Lambda$. Let $L_{\le r}(B)$ be the infimum of $E_0/(E_D+E_0)$ over all such packets of positive total energy and all $|D|\le r$. Smooth compact support and the zero count imply finiteness. Counts of targets here are counts of *distinct* ordinates, not counts with multiplicity. Put $\ell_j(x)=\log^{\circ j}(\max\{x,\exp^{\circ j}(1)\})$ for $j=2,3$.

**Theorem.** There are absolute constants $K,C>0$ such that, with $s=B+2$, $h=\pi/(s-1)$, $R=\exp(K e^s)$, and
$$
 n_*=\lfloor 2R/h\rfloor+2+3r,
$$
the following hold for every integer $r\ge1$:
$$
 E_D \le C r s^4(Cs)^{2n_*} E_0,\qquad
 \ell_3(1/L_{\le r}(B))\le \max\{B,\ell_2(r)\}+C.
 \tag{1}
$$
In particular $\ell_3(1/L_{\le r}(B))\le B+O(1)$ uniformly for $r\le R$. Neither separation of the target points nor a bound on their heights or multiplicities is assumed. The center of a conjugate pair is not privileged; the target and the packet may depend on one another.

**Cardinality converse.** There are absolute $c>0$ and $r_0$ such that for $B\ge4$ and $r\ge r_0$,
$$
 \log(1/L_{\le r}(B))\ \ge\ c B\,r/\log(e+r).
 \tag{2}
$$
At every *fixed* $B\ge4$, as $r\to\infty$,
$$
 \ell_3(1/L_{\le r}(B))=\log\log r+o_B(1).
 \tag{3}
$$
This sharpness in target cardinality uses the **actual** scalar spectrum. It does not show that the coefficient of $B$ in (1) is sharp as $B\to\infty$ at fixed $r$. Nor does (3) identify an asymptotic constant on the unlogged energy scale.

# How much spectral mass is available near a remote center?

Let $w(x)=\log(e+|x|)$. We need the following two bounds, with absolute implied constants:
$$
 m_t\ll w(t),\qquad
 \sum_{|t-x|\le h/2}m_t\ \gg\ w(x)/s^2\quad(|x|\ge R).
 \tag{4}
$$
For the first, the local mass is bounded by the count on a fixed larger interval with endpoints not at zeros. Subtract the Riemann--von Mangoldt formula at the endpoints and use $S(T)=O(\log T)$ (under RH even the stronger bound of [1, Theorem 1] applies). This gives $O(\log(e+|t|))$ for the whole interval at large height. A compact interval contains only finitely many zeros and the negative heights follow by reflection. The same formula gives the global count $\sum_{|t|\le T}m_t\ll (1+T)\log(e+T)$.

Here is the quantitative step in the centered window test [3]. Put $a=\pi/(2s)$, $l=h/2$, and $g(u)=\cos(au)$ on $[-s,s]$, zero elsewhere. Define
$$
 G(z)=\int g(u)e^{izu}\,du=\frac{2a\cos(sz)}{a^2-z^2},
 \qquad H(z)=(l^2-z^2)G(z)^2
$$
with its removable singularities filled in. On the real line $H\le0$ off $(-l,l)$ and $H_+\le l^2(2s)^2\ll1$. Since $g$ vanishes at the endpoints, its weak derivative is its interior derivative extended by zero. Plancherel gives
$$
 \int H=2\pi s(l^2-a^2)\asymp s^{-2},\qquad
 \int |H|\le 2\pi s(l^2+a^2)\ll s^{-1}.
$$
For $x\ge10$ apply the explicit formula [1, Lemma 4, (3.1)] to $H(\,\cdot-x)$, which is entire, real on the real axis, and decays quadratically on the required strip for fixed $s,x$. Its gamma contribution is $(\log x)/(2\pi)\int H+O(s^{-1})$. Indeed the real gamma logarithmic derivative is $\tfrac12\log x+O(1)$ within $x/2$ of $x$ and grows at most logarithmically elsewhere. The complementary integral is bounded by $O(\log x/(s^2x))$ using $|H(v)|\ll 1/(s^2v^2)$ for $|v|>x/2$. The pole terms cost $O(e^s/(s^2x^2))$.

In the convention $\widehat H(\eta)=\int H(v)e^{-2\pi i\eta v}\,dv$, put $\xi=2\pi\eta$. The transform is $2\pi$ times the overlap integral of $l^2g(u+\xi)g(u)-g'(u+\xi)g'(u)$. The support overlap and derivative bound give
$$
 |\widehat H(\xi/(2\pi))|\ll (2s-|\xi|)_+/s^2 .
$$
Translation changes only the phase. The explicit formula evaluates this at $\xi=\pm\log n$. Chebyshev's bound $\sum_{n\le X}\Lambda_{\rm vM}(n)\ll X$ applied in shells $j\le2s-\log n<j+1$ bounds the total prime contribution by $C e^s s^{-2}\sum_{j\ge0}(j+1)e^{-j/2}$. RH makes the zero arguments real. Therefore
$$
 \sum_t m_t H(t-x)\ge c\,\log x/s^2-C e^s/s^2 .
$$
Choose $K$ so the second term is at most half the first for $x\ge R$. Discard the nonpositive exterior, divide by the absolute supremum bound on $H_+$, and reflect to negative $x$. This proves (4). A result that merely guarantees one ordinate in each window would not give (4).

# A net and multiplier chosen for one erased ordinate

Fix $d\in D$; if $D$ is empty there is nothing to bound. The set of bad centers is
$$
 J=[-R,R]\cup\bigcup_{u\in D}[u-h/2,u+h/2].
$$
For $x\notin J$, its closed radius-$h/2$ window is disjoint from $D$. Weighted averaging and (4) give at least one actual survivor $t_x$ in that window with $|F(t_x)|^2\le C E_0s^2/w(x)$. This uses the *surviving* energy. Also $w(t_x)\ll w(x)$ since $h<1$.

For every closed lattice cell $[d+jh,d+(j+1)h]$ intersecting $J$, retain its midpoint $a=d+(j+\tfrac12)h$. An interval of length $L$ meets at most $\lfloor L/h\rfloor+2$ cells even when both endpoints touch cell boundaries. This follows by counting integers in an interval of length $L/h+1$. Thus there are $1\le n\le n_*$ retained midpoints. The union of these and the selected survivors is an $h/2$-net: it covers the bad centers by their containing cells and the other centers by their own chosen samples. No uniform separation of actual zeta ordinates is needed.

Set $b=1/4$. For each retained midpoint form
$$
 \omega_a=\min\{b/n,\pi/(2|a-d|)\},\qquad
 P_d(t)=\prod_a\sin\big(\omega_a(t-a)\big).
$$
All $a$ differ from $d$. This is bounded by one on the real line, kills every artificial node, and has type at most $\sum_a\omega_a\le b$. The cap on an individual frequency prevents a remote artificial zero from accidentally annihilating the target. Order midpoints by increasing distance. On the full half-step lattice the distances are $h/2,h/2,3h/2,3h/2,\ldots$, so the $i$th retained distance is at least $ih/4$. The elementary chord bound for the sine on $[0,\pi/2]$ now yields
$$
 |\sin(\omega_a(d-a))|\ge \min\{1,2b|a-d|/(\pi n)\}
 \ge \frac{bhi}{2\pi n},\qquad
 |P_d(d)|\ge\left(\frac{bh}{2\pi e}\right)^n .
$$
Here $bh<2\pi$ and $n!\ge(n/e)^n$.

One more multiplier transfers the unbounded mass scale from the target to a surviving window: set $Q_d(t)=\operatorname{sinc}((t-d)/4)$, with $\operatorname{sinc}(y)=\sin(y)/y$ and $\operatorname{sinc}(0)=1$. Then
$$
 w(d)|Q_d(t)|^2\ll w(t).
$$
Indeed $w(d)\le w(t)+\log(1+|d-t|)$ and $|Q_d(t)|^2\le\min(1,16/|t-d|^2)$. Their excess product is bounded by an absolute constant, absorbed into $w(t)\ge1$. Thus $|FP_d Q_d|^2$ is at most $CE_0s^2/w(d)$ on the selected survivors and zero on the artificial samples.

The bounded entire product has type $\sigma\le B+1/2$. Olevskii--Ulanovskii [2, Theorem 3] bounds its real-axis supremum by its net supremum times $\sec(\sigma h/2)$. Here $\pi/2-(B+1/2)h/2=\pi/(4(s-1))$, so this costs $\ll s$. At $d$, $Q_d(d)=1$, giving
$$
 w(d)|F(d)|^2\ll s^4\left(\frac{2\pi e}{bh}\right)^{2n}E_0.
$$
Apply (4) at $d$ and sum over at most $r$ erased nodes. This proves the first inequality of (1). In particular $E_0=0$ forces zero total energy. Uniformly,
$$
 \log(1/L_{\le r}(B))\ll(sR+r)\log s .
 \tag{5}
$$
To take logarithms, let $X=\max(\log R,\log(e^e+r))$. The log of the right-hand side of (5) is at most $X+O(\log s)$, with $X\ge K e^s$. One more logarithm gives at most $\log X+O(1)$, even with lower clipping. This is the second inequality of (1).

# A test packet proving the cardinality converse

Fix once and for all one actual ordinate $d_0$. For $r$ large set $T=r/(A\log(e+r))$, where $A$ is a large absolute constant. Taking $r_0$ large enough ensures $T\ge |d_0|+2$. The global zero count following (4) shows that the set $D=\{t\in\Lambda:|t-d_0|<T\}$ has at most $r$ distinct elements. It contains $d_0$.

Let $U$ be the angular transform of a smooth nonnegative bump of integral one supported in $[-B/2,B/2]$. It has $U(0)=1$ and $\|U\|_\infty\le1$ on the real line. Take $k=\lfloor BT/4\rfloor$ and
$$
 F(t)=U(t-d_0)
       \operatorname{sinc}\!\left(\frac{B(t-d_0)}{2k}\right)^k .
$$
In the profile variable this is convolution of the bump with $k$ normalized boxes, followed by modulation. Hence the profile is smooth, compactly supported in $[-B,B]$, and $F(d_0)=1$. For $|t-d_0|\ge T$ we have
$$
 |F(t)|^2\le 4^{-k}(T/|t-d_0|)^{2k}.
$$
On the $j$th dyadic shell $2^j T\le |t-d_0|<2^{j+1}T$ the full mass is $O(2^j T(\log(e+T)+j))$, by the same global count. Since $k\ge BT/8\ge 1$ for large $r$, summing the geometric series gives $E_0\ll T\log(e+T)4^{-k}$. The denominator is at least $m_{d_0}\ge1$, so for large $r$ the polynomial prefactor is absorbed in $\exp(-cBT)$, uniformly for $B\ge4$. This proves (2). For $B$ fixed, (2) and (5) sandwich $\log(1/L_{\le r}(B))$ between $c_B r/\log(e+r)$ and $C_B r$ for sufficiently large $r$. Taking two more logarithms proves (3). No synthetic spectrum or optimizer is used.

# Scope and sources

This is a static scalar calibration result. It neither alters the N-wave determinant obstruction nor describes the N-wave evolution. The estimates are conditional on classical RH and use the complete multiplicity-weighted spectrum; they do not imply a simple-only, thinned-spectrum, finite-height, or Artin-spectrum theorem. The converse is for the stated complex packet class. No practical numerical floor, sharp constant in (5), certification of RH, or priority claim is made. The replay checks finite estimates and implementation identities, not the analytic theorem.

1. E. Carneiro, V. Chandee and M. B. Milinovich, [*A note on the zeros of zeta and L-functions*](https://arxiv.org/pdf/1503.00955v1), §1 and Lemma 4, equation (3.1).
2. A. Olevskii and A. Ulanovskii, [*On Beurling's sampling theorem in real Euclidean space*](https://arxiv.org/pdf/1106.0576), Theorem 3 (one-dimensional interval bandwidth).
3. [*A quantitative leakage floor for packets sampled at zeta zeros*](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.63), centered explicit-formula test and fixed-target result. The arithmetic sign test is reused here; the moving net, logarithmic weight compensation and cardinality converse are the additions.
