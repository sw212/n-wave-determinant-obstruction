---
title: "How many distinct zeta ordinates can a packet lose?"
subtitle: "Sharp fixed-bandwidth logarithmic leakage under the Riemann hypothesis"
date: "1 January 2027"
geometry: margin=0.85in
fontsize: 11pt
---

# Statement

Assume the classical Riemann hypothesis (RH). Let $\Gamma$ be the set of distinct **signed** ordinates of all nontrivial zeros of the Riemann zeta function; let $m_t$ be the full multiplicity at $t$. Fix an angular half-bandwidth $B\ge4$. For complex $f\in C^\infty_c(\mathbb R)$ supported in $[-B,B]$, put $F(z)=\int f(u)e^{izu}\,du$. Given $D\subset\Gamma$, set
$$
 E_s=\sum_{t\in\Gamma\setminus D}m_t|F(t)|^2,\qquad
 E_d=\sum_{t\in D}m_t|F(t)|^2,\qquad
 L_r(B)=\inf_{|D|\le r,\ E_s+E_d>0}\frac{E_s}{E_s+E_d}.
$$
The infimum ranges over the packets as well. Both energies converge by rapid decay and the zero count. Erasing one ordinate erases **all** its multiplicity at a cost of one, no matter its height.

**Theorem.** For every fixed $B\ge4$, as the integer $r\to\infty$,
$$
 c B\frac r{\log(e+r)}
 \ \le\ \log\frac1{L_r(B)}
 \ \le\ C_B\frac r{\log(e+r)} .
$$
Here $c>0$ is absolute; the upper constant and onset can depend on $B$. In particular the order is sharp, without a simplicity conjecture. The lower bound is the concentration example of [2]. The previous upper bound in [3] was $O_B(r/\log\log r)$, obtained by converting a multiplicity-discounted price to cardinality. Instead we estimate the cost of emptying **many windows in a single interval**, then interpolate on the windows that survive. No leading constant, uniform joint limit in $B,r$, result on simple zeros alone, or statement about N-wave dynamics is asserted.

# A translated local second moment for multiplicity

Write $w(x)=\log(e+|x|)$. For any interval $I$ of length $L$ and center $T$, put $W=\log(e+|T|+L)$. For all sufficiently large $L$, uniformly in both $T$ and $L$,
$$
 \sum_{t\in\Gamma\cap I}m_t^2\ \ll\ \frac{L W^2}{\log L}. \tag{1}
$$
This is a local bound, not a pointwise small-multiplicity hypothesis. Here is a proof to record the uniformity at arbitrarily large heights and across height zero.

Let $a=(\log L)/16\ge1$, $Y=e^{2a}=L^{1/8}$ and $\phi(v)=(\sin(v)/v)^2$, with $\phi(0)=1$. Set
$$
 S_a(x)=\sum_{t\in\Gamma}m_t\phi(a(t-x)).
$$
The translated test $h_x(z)=\phi(a(z-x))$ is real on the real axis, entire and decays quadratically on each fixed horizontal strip. Apply the explicit formula [1, Lemma 4] to $h_x$; this lemma does not require an even test. Its cycle-frequency transform at $\xi$ is $(\pi/a)e^{-2\pi i x\xi}(1-\pi|\xi|/a)_+$. RH makes every zero argument real. We estimate the three contributions on $J=I+[-1,1]$.

* On the real line the archimedean weight (the real logarithmic gamma derivative and constant) is $O(w(v))$, by Stirling away from the origin and continuity on bounded intervals. Since $w(x+y)\le w(x)+\log(1+|y|)$ and $\phi(ay)\ll(1+a^2y^2)^{-1}$, the archimedean contribution is $O((1+w(x))/a)=O(W/a)$ on $J$.
* The two poles contribute $h_x(i/2)+h_x(-i/2)$. Each is $O(e^a/[a^2(1+x^2)])$: use $|\sin(a(-x\pm i/2))|\le e^{a/2}$ and $|-x\pm i/2|^2=x^2+1/4$. The integrated square over **all** real $x$ is $O(e^{2a}/a^4)=O(L)$, also covering intervals meeting the origin.
* The prime contribution is a constant multiple of $a^{-1}\operatorname{Re}\sum_{n\le Y} b_n n^{ix}$, where $b_n=\Lambda(n)n^{-1/2}(1-\log n/(2a))$ for $n\ge2$ and $\Lambda$ is von Mangoldt's function. Chebyshev's bound $\sum_{n\le y}\Lambda(n)\ll y$ gives $\sum_{n\le Y}|b_n|^2\ll (\log Y)^2\ll a^2$: on a dyadic shell $2^j\le n<2^{j+1}$ use $\Lambda(n)^2\le\log(n)\Lambda(n)$ to obtain $O(j+1)$. For distinct $n,m\le Y$, $|\log(n/m)|\ge1/Y$ by the mean value theorem. Thus integrating each off-diagonal exponential over $J$ costs at most $2Y$ in absolute value, regardless of the starting point. By Cauchy--Schwarz,
$$
 \int_J\left|\sum b_n n^{ix}\right|^2 dx
 \ \le\ (|J|+2Y^2)\sum |b_n|^2 .
$$
After division by $a^2$ this is $O(L)$.

Combining, $\int_J S_a(x)^2dx\ll L W^2/a^2+L\ll L W^2/a^2$, since $W\ge \log L$. Positivity on RH gives $S_a(x)^2\ge\sum_{t\in I}m_t^2\phi(a(t-x))^2$. For each such $t$, $[t-1/a,t+1/a]\subset J$, and $\phi(v)\ge(\sin 1)^2$ for $|v|\le1$. Integrating yields (1). Discarding positive cross terms loses nothing needed here; overlapping neighborhoods and repeated zeros cause no problem.

# How many surviving windows are needed?

Take $\sigma=B+1$ and $\delta=1/(1000\sigma)$. Two classical arithmetic consequences suffice besides (1). First, for some $R_B,c_B>0$, any closed window $[x-\delta/2,x+\delta/2]$ centered at $|x|>R_B$ has multiplicity mass $\ge c_B w(x)$. Indeed the Riemann--von Mangoldt formula [1, §1] and $S(t)=O(\log t/\log\log t)$ on RH [1, Thm. 1] give main term $\delta\log x/(2\pi)$ and an $o_\delta(\log x)$ error at positive heights, and reflection gives negative heights. One may use the interior interval of half the length with nonzero endpoints by limits, or count endpoint half-weights, both dominated by the closed-window count. Second, $m_t\ll w(t)$ at all heights by the ordinary unit-interval zero count, again with multiplicity; bounded heights present no exception after increasing the constant.

Fix $r$ large and $L=A_B r/\log(e+r)$, with $A_B$ chosen below. In **every** interval $I$ of length $L$, place disjoint closed windows of width $\delta$ with centers at spacing $2\delta$, fully inside $I$ (for example start half a window from its left edge). There are at least $L/(2\delta)-1$. Discard the windows centered in $[-R_B-\sqrt L,R_B+\sqrt L]$; at most $O_B(1+\sqrt L)$ are lost. At remaining centers $w(x)\asymp W$ with absolute comparison for large $L$: if $|T|>2L$, all such points have size comparable to $|T|$; otherwise $W\le\log(e+3L)$ and $|x|>\sqrt L$. Choose $\eta_B>0$ such that the initial mass of every remaining window is at least $2\eta_B W$.

Call one of these remaining windows depleted if its survivor mass is $<\eta_B W$. Each depleted window costs at least $\eta_B W$ of erased mass. Windows do not share even an endpoint. By (1),
$$
 \sum_{t\in D\cap I}m_t
 \le\sqrt{|D\cap I|\sum_{t\in I\cap\Gamma}m_t^2}
 \ll W\sqrt{\frac{rL}{\log L}}.
$$
Consequently the number depleted is $O_B(\sqrt{rL/\log L})$. Dividing by $L$ gives $O_B(\sqrt{r/(L\log L)})$, whose limsup is $O_B(1/\sqrt{A_B})$. Choose $A_B$ large enough and then $r$ large enough. At least $L/(5\delta)$ good windows survive, uniformly in $I,D$. This is where the distinct-count constraint enters; a pointwise bound on $m_t$ alone gave a weaker scale.

Every good window contains a survivor $s_j$ with $|F(s_j)|^2\le E_s/(\eta_B W)$, by the multiplicity-weighted average in that window. In particular $w(s_j)|F(s_j)|^2\ll_B E_s$. The selected $s_j$ are separated by at least $\delta$. Good samples and windows can depend on $F,D,I$. Only their abundance, separation, and energy estimate are used.

# Interpolation at the maximum of a localized packet

Fix an arbitrary erased target $d$. Write $Q_d(t)=\operatorname{sinc}(t-d)$, with $\operatorname{sinc}(v)=\sin(v)/v$ continued at zero. Then $Q_d(d)=1$, and $w(d)|Q_d(t)|^2\ll w(t)$ since $w(d)\le w(t)+\log(1+|d-t|)$ and $|Q_d(t)|\le\min(1,1/|t-d|)$. Thus $G=FQ_d$ has bandwidth at most $\sigma$ and at every selected survivor
$$
 |G(s_j)|\ll_B\sqrt{E_s/w(d)}. \tag{2}
$$
Bandwidth follows by writing $Q_d$ as the modulated Fourier transform of the uniform density on $[-1,1]$. The product has an integrable compactly supported profile. It tends to zero on the real axis. If $M=\|G\|_\infty>0$, its real-line maximum of modulus is attained at $x_*$. Rotate by a constant phase and take $g(t)=\operatorname{Re}(e^{-i\theta}G(t))$ so $g(x_*)=M$. Its entire extension is half the sum of $e^{-i\theta}G(z)$ and its conjugate reflection. This ensures the interpolation remainder can be applied to a **real** function, even though $f$ is complex.

For clarity the derivative estimate needed here is
$$
 |g^{(n)}(t)|/n!\le M(e\sigma/n)^n. \tag{3}
$$
Indeed $|G(x+iy)|\le Me^{\sigma|y|}$. To see this in the upper half-plane, $G(z)e^{i\sigma z}$ is bounded there by the profile's $L^1$ norm; divide by $1-i\epsilon z$ and apply the maximum principle on expanding semicircles. The real boundary bound is $M$ and the circular-arc bound tends to zero. Send $\epsilon\downarrow0$; reflect in the lower half-plane. The same modulus bound holds for the entire extension of $g$. Apply Cauchy's estimate at radius $n/\sigma$ to obtain (3).

Use $I=[x_*-L/2,x_*+L/2]$. It supplies at least $L/(5\delta)=200\sigma L$ good points, enough to select $n=\lceil 4e\sigma L\rceil$ of them. Order the selected nodes $s_1<\cdots<s_n$. If $x_*$ is a node, (2) suffices. Otherwise the real Lagrange remainder and (3) bound the error of degree-$(n-1)$ interpolation at $x_*$ by
$$
 M(e\sigma/n)^n\prod_j |x_*-s_j|\le M(e\sigma L/n)^n\le 4^{-n}M.
$$
Since $|s_j-s_k|\ge\delta|j-k|$, the sum of the absolute Lagrange coefficients is at most
$$
 \sum_{j=1}^n \frac{(L/\delta)^{n-1}}{(j-1)!(n-j)!}
 =\frac{(2L/\delta)^{n-1}}{(n-1)!}
 \le e^{C_B L}.
$$
In the last inequality use $(n-1)!\ge((n-1)/e)^{n-1}$ and $n\asymp_B L$; there is no spurious $L\log L$ in this bound. Absorbing the remainder gives $M\le e^{C_B L}\sqrt{E_s/w(d)}$. This also holds if $M=0$. Evaluating at $d$ and squaring (enlarging constants) yields $w(d)|F(d)|^2\le e^{C_B L}E_s$ uniformly for **every** erased target, not only one near a dense block. Summing with weights $m_d/w(d)\ll1$ gives $E_d\le r e^{C_B L}E_s$. This also rules out $E_s=0$ when the total energy is positive. Since $\log(1+r)=o(L)$, the asserted upper bound follows.

# Matching example and limits

For completeness fix a single actual ordinate $d_0$. By the zero count, all ordinates $|t-d_0|<T$ have total mass $O(T\log(e+T))$ for large $T$ and hence constitute at most $r$ distinct targets if $T=r/(A\log(e+r))$ with sufficiently large absolute $A$. Let $U$ be the Fourier transform (same angular convention) of a smooth nonnegative bump of integral one supported in $[-B/2,B/2]$. With $k=\lfloor BT/4\rfloor$ take
$$
 F(t)=U(t-d_0)\operatorname{sinc}\!\left(\frac{B(t-d_0)}{2k}\right)^k .
$$
The profile is a modulated convolution of the bump with $k$ normalized boxes, hence admissible. $F(d_0)=1$. On $2^jT\le|t-d_0|<2^{j+1}T$, $|F(t)|^2\le4^{-k}2^{-2kj}$ and the total multiplicity is $O(2^jT(\log(e+T)+j))$. Summing gives $E_s\ll T\log(e+T)4^{-k}$ whereas the total energy is at least one. This proves the matching lower bound.

The theorem closes the fixed-$B$ **order** question, not the limiting constant. Neither the multiplicity-weighted estimate nor the construction presumes that the critical zeros are simple. A uniform law when $B$ grows, or an exact constant at fixed $B$, would require additional analysis. Finite checks accompanying this note test the estimates and case distinctions, not RH or the asymptotic statement itself. No historical priority claim is made.

# References

1. E. Carneiro, V. Chandee and M. B. Milinovich, [*A note on the zeros of zeta and L-functions*](https://arxiv.org/pdf/1503.00955v1), §1, Theorem 1 and Lemma 4 (translated explicit formula).
2. [*Packet leakage after moving erasures on the zeta spectrum*](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.64), actual-ordinate concentration example.
3. [*The price of erasing zeta ordinates*](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.65), fixed-price theorem and previous cardinality bracket.
