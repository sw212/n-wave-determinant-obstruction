---
title: "The price of erasing zeta ordinates"
subtitle: "Sharp fixed-bandwidth order for packet leakage under the Riemann hypothesis"
date: "1 January 2027"
geometry: margin=0.9in
fontsize: 11pt
---

# What an erasure costs

Let $\Lambda$ be the set of distinct signed ordinates of the nontrivial zeros of the Riemann zeta function, with multiplicities $m_t$. Assume classical RH throughout. We sample the entire functions
$$
 F(z)=\int_{-B}^{B} f(u)e^{izu}\,du,\qquad
 f\in C^\infty_c(\mathbb R;\mathbb C),\quad
 \operatorname{supp}f\subset[-B,B],\quad B\ge4 .
$$
For $D\subseteq\Lambda$, possibly infinite, write $E_D=\sum_{d\in D}m_d|F(d)|^2$ and $E_0=\sum_{t\in\Lambda\setminus D}m_t|F(t)|^2$. Both are finite by rapid decay and the zero count. Define
$$
 w(t)=\log(e+|t|),\qquad M(D)=\sum_{d\in D}\frac{m_d}{w(d)},\qquad
 \mathcal L(B,M)=\inf_{M(D)\le M,\ E_0+E_D>0}\frac{E_0}{E_0+E_D},
$$
where the infimum ranges over the stated packet class as well as over $D$. This price discounts the increasing zero density at high ordinates; it is not the number of zeros erased. For a finite budget $M\ge0$, put $s=B+2$, $h=\pi/(s-1)$ and $R=\exp(K e^s)$.

**Theorem.** For absolute constants $C,K,c,M_0>0$ the following hold:
$$
 \begin{split}
 E_D &\le C M s^4(Cs)^{2n}E_0\quad(M(D)\le M),\\
 n&=\lceil 2R/h+2+Cs^2M\rceil,\\
 \log(1/\mathcal L(B,M))&\ge cBM\qquad(M\ge M_0).
 \end{split}
$$
In particular $\mathcal L(B,M)>0$ for every finite $M$, $\mathcal L(B,0)=1$, and at every fixed $B\ge4$,
$$
 \log(1/\mathcal L(B,M))=\Theta_B(M)\qquad(M\to\infty).
$$
There exist infinite sets of arbitrarily small positive price. The order law concerns the first logarithm of inverse leakage, not just an iterated logarithm. We do not obtain its leading constant.

For comparison define $L_{\le r}(B)$ using the constraint $|D|\le r$ on **distinct** ordinates instead of a price budget. At fixed $B$ and as $r\to\infty$,
$$
 c B\,r/\log(e+r)\ \le\ \log(1/L_{\le r}(B))\ \le\ C_B\,r/\log\log r .
$$
Only the upper bound in this comparison improves the previous cardinality estimate [3]. The two orders in $r$ do not match.

# The centered window estimate

The arithmetic input to the proof is a mass estimate, not just a bound on gaps. Uniformly for $|x|\ge R$,
$$
 \sum_{|t-x|\le h/2}m_t\ \ge\ c_0 w(x)/s^2. \tag{1}
$$
For clarity, here is the test from [3]. Set $l=h/2$, $a=\pi/(2s)$, and $g(u)=\cos(au)$ for $|u|\le s$, zero outside. Its angular transform is $G(v)=2a\cos(sv)/(a^2-v^2)$ with removable singularities. The real even test $H(v)=(l^2-v^2)G(v)^2$ is nonpositive outside $(-l,l)$ and has $\sup H_+\ll1$. Plancherel, with no derivative delta masses since $g(\pm s)=0$, gives
$$
 \int H=2\pi s(l^2-a^2)\asymp s^{-2},\qquad
 \int |H|\le2\pi s(l^2+a^2)\ll s^{-1}.
$$
Apply [1, Lemma 4] to $H(\,\cdot-x)$ for $x\ge10$. The gamma term is $(\log x)/(2\pi)\int H+O(s^{-1})$: on $|v|\le x/2$ the gamma weight at $x+v$ differs from its log approximation by $O(1)$, and on the tail $|H(v)|\ll 1/(s^2v^2)$ bounds the integrated error by $O((\log x)/(s^2 x))$. The pole terms are $O(e^s/(s^2x^2))$. For the prime sum, in angular variable $\xi=\pm\log n$ the Fourier transform of $H$ is bounded by $C(2s-|\xi|)_+/s^2$. In fact it is $2\pi$ times the overlap integral of $l^2g(u+\xi)g(u)-g'(u+\xi)g'(u)$, and translation changes only its phase. Using $\sum_{n\le X}\Lambda_{\rm vM}(n)\ll X$ in shells $j\le2s-\log n<j+1$, the prime term is $O(e^s s^{-2}\sum_{j\ge0}(j+1)e^{-j/2})$. All zero arguments are real by RH. Consequently $\sum_t m_t H(t-x)\ge(c\log x-Ce^s)/s^2$. Choose $K$ absolute and large, discard the nonpositive exterior, and divide by $\sup H_+$. Reflection proves (1) at negative heights.

# Covering the depleted windows

Call a center bad if $|x|\le R$ or if the surviving mass of its closed radius-$h/2$ window is less than $c_0w(x)/(2s^2)$. At every good center, one surviving sample $t$ in that window satisfies $w(t)|F(t)|^2\le C E_0 s^2$, by averaging the surviving energy and using $w(t)\asymp w(x)$ for $|t-x|\le h/2<1$.

Fix $d\in D$. Partition using closed cells $[d+jh,d+(j+1)h]$ (adjacent endpoints shared). Mark every cell meeting $[-R,R]$ and every remaining cell containing a bad center. The former count is at most $\lfloor 2R/h\rfloor+2$, including endpoint contacts. For a remaining marked cell with midpoint $a$, take a bad center $x$ in it. By (1) the erased ordinates in its window have mass at least $c_0 w(x)/(2s^2)$. Each has $|t-a|\le h$ and $w(t)\ll w(x)$, so
$$
 \sum_{d'\in D:\ |d'-a|\le h} m_{d'}/w(d')\ \ge\ c_1/s^2.
$$
Every erased ordinate is charged by at most three midpoints since they have spacing $h$; three really can occur with closed intervals. Applying this bound first to every finite selection of marked exterior cells proves there are at most $3s^2 M/c_1$ of them. Thus the number $N$ of all marked midpoints is finite, $1\le N\le n$, even if $D$ is infinite. These midpoints together with all survivors satisfying the good-sample bound form an $h/2$-net: a bad center lies in a marked cell, and every good center has its own nearby acceptable sample.

# One target at a time; the same bound at every height

For each marked midpoint choose $\omega_a=\min\{1/(4N),\,\pi/(2|a-d|)\}$. The function $P(t)=\prod_a\sin(\omega_a(t-a))$ has bandwidth at most $1/4$, vanishes at all artificial samples, and is bounded by one on the real axis. The ordered distances $|a_i-d|$ are at least $ih/4$ because the full half-step lattice has distances $h/2,h/2,3h/2,3h/2,\ldots$. By the sine chord bound applied in $[0,\pi/2]$, every target factor is at least $ih/(8\pi N)$ in magnitude, and $N!\ge(N/e)^N$ gives $|P(d)|\ge[h/(8\pi e)]^N$.

Put $Q(t)=\operatorname{sinc}((t-d)/4)$, with $\operatorname{sinc}(y)=\sin(y)/y$ and value one at zero. Then $w(d)|Q(t)|^2\ll w(t)$: use $w(d)\le w(t)+\log(1+|t-d|)$ and $|Q|^2\le\min(1,16/|t-d|^2)$. Thus $|FPQ|^2\le CE_0s^2/w(d)$ throughout the net. The product belongs to the Bernstein space of the angular interval $[-\sigma,\sigma]$, $\sigma=B+1/2$. By [2, Theorem 3], the supremum norm on the line is at most the net supremum times $\sec(\sigma h/2)\ll s$; indeed $\pi/2-\sigma h/2=\pi/(4(s-1))>0$. At the target this yields
$$
 w(d)|F(d)|^2 \le C s^4(Cs)^{2n}E_0 .
$$
Multiply this *uniform* estimate by $m_d/w(d)$ and sum over $D$ using nonnegativity. This proves the theorem's first inequality, also when $E_0=0$; no quotient by vanishing energy was used. At fixed $B$, taking the logarithm of $1+CMs^4(Cs)^{2n}$ bounds the inverse leakage logarithm by $O_B(1+M)$.

# The converse on the actual spectrum

The Riemann--von Mangoldt count [1, §1] gives $\sum_{|t|\le X}m_t\ll(1+X)\log(e+X)$. Hence $\sum_{|t|\le X}m_t/w(t)\ll1+X$: on a dyadic shell $2^j\le|t|<2^{j+1}$ divide the mass $O((j+1)2^j)$ by $w(t)\gg j+1$, then sum. Fix one actual ordinate $d_0$ once and for all. The cost of $D_T=\{t: |t-d_0|<T\}$ is at most $A T$ for $T\ge |d_0|+2$ with absolute $A$. Take $T=M/(2A)$ for $M$ large.

Let $U$ be the angular transform of a smooth nonnegative bump of integral one supported in $[-B/2,B/2]$. Set $k=\lfloor BT/4\rfloor$ and
$$
 F(t)=U(t-d_0)\operatorname{sinc}\!\left(\frac{B(t-d_0)}{2k}\right)^k.
$$
Convolving the bump with $k$ normalized boxes of half-width $B/(2k)$ and modulating yields an admissible profile with $F(d_0)=1$. On $2^jT\le|t-d_0|<2^{j+1}T$, $|F(t)|^2\le4^{-k}2^{-2kj}$ and the full multiplicity is $O(2^jT(\log(e+T)+j))$. The geometric sum bounds $E_0$ by $C T\log(e+T)4^{-k}$ whereas $E_0+E_D\ge m_{d_0}\ge1$. Since $k\ge BT/8$ for large $T$ and $B\ge4$, this exhibits leakage at most $\exp(-cBM)$ uniformly in $B$. For distinct-count budgets instead set $T=r/(A'\log(e+r))$ with a large absolute $A'$; the same zero count makes $|D_T|\le r$, and the same packet proves the stated cardinality lower bound.

# From price to cardinality

For positive ordinates $t$, the **one-sided** counts differ by $m_t$, not by $m_t/2$. The midpoint convention at a zero is immaterial: [1, Lemma 3] writes $N$ as a continuous gamma contribution plus $S+1$, so $m_t=S(t+)-S(t-)$. Apply [1, Theorem 1] to both off-zero limits and reflect to negative $t$:
$$
 \frac{m_t}{w(t)}\ll\frac{1}{\log\log |t|}\qquad(|t|\to\infty).
$$
Consequently one can choose infinitely many increasing actual ordinates with respective prices below $\varepsilon 2^{-j}$ for any $\varepsilon>0$. For any set of at most $r$ distinct targets, the low ordinates $|t|\le\sqrt r$ have combined price $O(1+\sqrt r)$ by the dyadic estimate. Every remaining ordinate costs $O(1/\log\log r)$ uniformly as $r\to\infty$. Applying the fixed-$B$ price theorem proves the asserted cardinality upper bound. It needs no uniform multiplicity conjecture beyond RH.

# Scope and sources

This is a static calibration statement on the complete, multiplicity-weighted scalar spectrum. It gives no theorem for the simple-only subsequence, for Artin zeros, or for N-wave dynamics. The order in the price is sharp at fixed bandwidth; neither a sharp joint law in $(B,M)$ nor an exact order for distinct-cardinality erasures is claimed. Numerical checks exercise finite estimates, not RH or the infinite theorem.

1. E. Carneiro, V. Chandee and M. B. Milinovich, [*A note on the zeros of zeta and L-functions*](https://arxiv.org/pdf/1503.00955v1), §1, Theorem 1, Lemmas 3 and 4.
2. A. Olevskii and A. Ulanovskii, [*On Beurling's sampling theorem in real Euclidean space*](https://arxiv.org/pdf/1106.0576), Theorem 3.
3. [*Packet leakage after moving erasures on the zeta spectrum*](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.64), finite-cardinality baseline and centered window estimate.
