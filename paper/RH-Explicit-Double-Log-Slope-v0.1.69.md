---
title: "An explicit upper double-logarithmic slope for fixed erased zeta ordinates"
subtitle: "Uniform translated pair selection and a Jensen converse"
date: "1 January 2027"
geometry: margin=0.85in
---

# Statement

Assume the classical Riemann hypothesis. Let $\Gamma$ be the set of distinct signed real ordinates of all nontrivial zeta zeros, with $m_t$ denoting the full multiplicity at each distinct ordinate. Fix any nonempty finite $D\subset\Gamma$. For a complex-valued $f\in C^\infty_c(\mathbb R)$ supported in $[-B,B]$ let $F(t)=\int f(u)e^{itu}du$. Define $E_s=\sum_{t\in\Gamma\setminus D}m_t|F(t)|^2$, $E_D=\sum_{d\in D}m_d|F(d)|^2$ and let $L_D(B)$ be the infimum of $E_s/(E_s+E_D)$ over packets with positive total sample energy.

**Theorem (conditional on RH).** In the angular Fourier convention just given,
$$
 2\ \le\ \liminf_{B\to\infty}\frac{\log\log(1/L_D(B))}{B}
 \ \le\ \limsup_{B\to\infty}\frac{\log\log(1/L_D(B))}{B}
 \ \le\ \frac{8}{5-\sqrt2\cot(1/\sqrt2)}=2.391628291216\ldots .               \tag{1}
$$
The lower bound is the previous theta-kernel result [1]. The upper bound follows below and improves the earlier unspecified absolute slope. This does not settle the sharp limit, does not assume simplicity, and does not observe zero derivatives. The proof uses real ordinates under RH only. The numerical constant is determined by the classical Montgomery--Taylor diagonal pair bound and its integer distinct-site refinement. The argument needs a pair estimate uniform over all translated intervals, not a global count up to a given height. It then extracts separated sites and applies Jensen's formula at a real maximum of the packet.

# A translated pair test

For $c=\sqrt2$ define $b(v)=c\cos(cv)/(2\sin(c/2))$ for $|v|\le1/2$ and zero otherwise. Then $b>0$ on its support, $\int b=1$, and its even autocorrelation is
$$
 a(s)=\int b(v)b(v+s)dv .
$$
It is supported in $[-1,1]$, positive on $(-1,1)$, and for $0\le s\le1$ it equals
$$
 a(s)=\frac{c^2}{4\sin^2(c/2)}
 \left(\frac{(1-s)\cos(cs)}2+\frac{\sin(c(1-s))}{2c}\right).       \tag{2}
$$
Thus $\int a=1$ and $a$ vanishes linearly at the endpoints. Put
$$
 A=a(0),\qquad C=\int_{-1}^1|s|a(s)\,ds,\qquad
 q(t)=\int_{-1}^1a(s)e^{ist}ds=\left|\int b(v)e^{itv}dv\right|^2
 \quad(t\in\mathbb R).
$$
In particular $q\ge0$, $q(0)=1$. Set $\lambda=A+C$. To evaluate it, let $U(v)=\int_{-1/2}^{1/2}|v-w|b(w)dw$. In the interior $U''=2b$ and $b''=-2b$, hence $b+U$ is affine and, being even, constant. At the endpoint it is $b(1/2)+1/2$ since $\int b=1$ and $\int wb(w)dw=0$. Multiplying by $b$ and integrating yields
$$
 \lambda=\int b^2+\iint|v-w|b(v)b(w)\,dv\,dw
        =\frac12+\frac1{\sqrt2}\cot(1/\sqrt2).                   \tag{3}
$$

For $H>1$ take the entire even real-axis test
$$
 h_H(x)=\int_{-1}^{1}\sqrt{a(s)}e^{iHsx}\,ds .
$$
Its angular transform (using $e^{-i\xi x}$ for the transform of a test function) is $(2\pi/H)\sqrt{a(\xi/H)}$. It satisfies the real-axis estimate $|h_H(x)|\ll(1+H|x|)^{-3/2}$. Indeed $\sqrt a$ on $[0,1]$ is smooth away from $1$ and equals $\sqrt{1-s}$ times a smooth positive function there. Integrating once by parts and bounding the remaining derivative integral by splitting at distance $(H|x|)^{-1}$ from the endpoint gives $O((H|x|)^{-3/2})$: on the outer portion integrate the derivative once more, using its second derivative bound $O((1-s)^{-3/2})$. The same argument on each half of the spectral support works in fixed horizontal strips for fixed $H$ (the additional exponential in the spectral variable is smooth); the constants need not be uniform there. Consequently this test meets the explicit formula's holomorphy and decay conditions. Plancherel gives the exact and nonnegative pair kernel
$$
 \int_{\mathbb R} h_H(x-t)h_H(x-u)\,dx
   =\frac{2\pi}{H}q(H(t-u)).                                     \tag{4}
$$
The function $h_H$ itself is not asserted nonnegative.

At zero the even extension of $\sqrt a$ can have a corner. Its boundary terms cancel when integrating by parts over the two half-intervals; jumps of its first derivative at zero contribute only $O((H|x|)^{-2})$. This is why the endpoint square-root singularity, not the corner, controls the tail.

# Uniform translated mean square

Fix $0<\eta<1$, let $J$ be any length-$L$ interval centred at $T$, $L\to\infty$, and put $H=(1-\eta)\log L$, $Y=e^H$ and $W=\log(e+|T|+L)$. All $o(1)$ estimates below are uniform in $T$, for fixed $\eta$. Riemann--von Mangoldt gives
$$
 \sum_{t\in J}m_t=(1+o(1))\frac{LW}{2\pi},\qquad
 \sum_{t\in[x,x+1]}m_t\ll w(x),\quad w(x)=\log(e+|x|).            \tag{5}
$$
Indeed the integral of the main density $w(x)/(2\pi)+O(1)$ over $J$ is $LW/(2\pi)+O(L)$, with endpoint counting errors $O(W)$, including intervals crossing zero by splitting into signs. The elementary density approximation uses $\int_J|w(x)-W|^2 dx\ll L$: when $|T|\ge2L$ the difference is bounded, otherwise scale $x$ by $L$ and use integrability of $(\log|x|)^2$ near zero.

Write $Z(x)=\sum_{t\in\Gamma}m_t h_H(x-t)$. The explicit formula [2] gives gamma density $w/(2\pi)+O(1)$ by Stirling, prime polynomial and pole terms:
$$
 \begin{aligned}
 Z(x)&=\sqrt A\,\frac{w(x)}H+O(1/H)+P(x)+U(x),\\
 P(x)&=-\frac2H\sum_{n\le Y}\frac{\Lambda(n)}{\sqrt n}\sqrt{a(\log n/H)}\cos(x\log n),\\
 U(x)&=h_H(x+i/2)+h_H(x-i/2).
 \end{aligned}
$$
For the gamma approximation use $\int h_H=2\pi\sqrt A/H$, absolute integrability with log weight, and $|w(x+y)-w(x)|\le\log(1+|y|)$. The spectral density of $U$ is twice that of $h_H$ times $\cosh(\xi/2)$. In particular
$$
 \int_{\mathbb R}|U(x)|^2dx=\frac{8\pi}{H}\int_{-1}^1 a(s)\cosh^2(Hs/2)\,ds\ll e^H/H=o(L).
$$
The gamma term differs from $\sqrt A\,W/H$ in $L^2(J)$ by $O(\sqrt L/H)$.

Write $p_n=(2/H)\Lambda(n)n^{-1/2}\sqrt{a(\log n/H)}$. The PNT gives
$$
 \sum_{n\le Y}p_n^2=4\int_0^1 s a(s)\,ds+o(1)=2C+o(1).
$$
For justification, prime powers of exponent at least two contribute $O(1)$ before the factor $H^{-2}$; partial summation of the PNT gives $\sum_{p\le e^{Hv}}(\log p)^2/p\sim H^2 v^2/2$ for every fixed $v>0$. The normalized measures on $[0,1]$ therefore converge against the continuous weight $a$. The polynomial has mean $o(1)$ on every translate of $J$: integrating each cosine costs $O(1/\log n)$ and $\sum|p_n|\ll\sqrt Y$. Its mean square is $(1/2)\sum p_n^2+o(1)=C+o(1)$. For the difference frequencies, $\log(n/m)\ge(n-m)/Y$ when $n>m$; the total off-diagonal error before dividing by $L$ is $O(Y\log(e+Y)\sum p_n^2)$ by $2|p_np_m|\le p_n^2+p_m^2$ and harmonic row sums. Sum frequencies cost $O(Y\sum p_n^2)$ by Cauchy--Schwarz. These bounds are $o(L)$, with no restriction on the translate. Hence
$$
 \frac1L\int_J |Z(x)|^2 dx
   = A(W/H)^2+C+o((W/H)^2).                                     \tag{6}
$$
Here $W/H\ge1$, so cross terms with the $o(1)$ errors and the mean of $P$ have the displayed uniform size.

**Why truncation is needed.** The signed test $h_H$ cannot be used to discard zero contributions pointwise. Define instead the finite sum $Z_J(x)=\sum_{t\in J}m_t h_H(x-t)$. We claim
$$
 \int_{\mathbb R} |Z_J(x)|^2dx
 \le L\big[A(W/H)^2+C+o((W/H)^2)\big].                           \tag{7}
$$
For details set $m=\sqrt L$. Inside $J$ and at least $m$ from its endpoints, the removed tails satisfy
$$
 |Z(x)-Z_J(x)|\ll H^{-3/2}m^{-1/2}(W+\log(e+m))
                 \ll H^{-3/2}m^{-1/2}W
$$
by the unit mass bound and the decay of $h_H$; the first inequality sums $(W+\log(e+n))/n^{3/2}$ over integers $n\ge m-1$. Divided by $W/H$ this is $o(1)$. On the two boundary collars of radius $m$ (both inside and outside $J$), use $|Z_J(x)|\ll W$, summing the decay over unit intervals in $J$; their total squared contribution is $O(mW^2)=o(L(W/H)^2)$. At distance $d\ge m$ outside $J$, use the smaller of the two bounds $O(WH^{-3/2}d^{-1/2})$ from unit mass and $O(LWH^{-3/2}d^{-3/2})$ from total mass. Their squared integral is $O(W^2H^{-3}(1+\log L))=o(L(W/H)^2)$. Together with (6) this proves (7).

# From multiplicities to separated distinct nodes

Fix $\beta>0$ small, and let $q_*=\min_{|u|\le\beta}q(u)>0$; $q_*\to1$ as $\beta\to0$. Counting ordered pairs of zero labels with multiplicity (including self pairs), (4) and (7) imply that the number $P_J$ of such pairs at separation at most $\beta/H$ satisfies
$$
 P_J q_*\frac{2\pi}{H}\le\int |Z_J|^2
 \le L[A(W/H)^2+C+o((W/H)^2)] .
$$
The label graph joins distinct labels at distance at most $\beta/H$, including all pairs of labels at the same node. If $N$ labels are present, there is an independent set of at least $N^2/P_J$: take a random ordering of the labels and retain each label earliest amongst its closed neighbourhood; adjacent labels cannot both be retained and the expected size $\sum_v 1/\deg_{\rm closed}(v)\ge N^2/P_J$ by Cauchy--Schwarz. The independent set therefore consists of distinct nodes separated by more than $\beta/H$. For a repeated ordinate of multiplicity $m$ the closed-pair count includes all $m^2$ ordered pairs of its labels, while the independent set uses at most one label there. Combining the count (5) with the pair bound and $W/H\ge1$ yields at least
$$
 (1-o(1))\frac{q_* LH}{2\pi}
 \frac{(W/H)^2}{A(W/H)^2+C}
 \ \ge\ (1-o(1))\frac{q_* LH}{2\pi\lambda}                        \tag{8}
$$
such nodes, uniformly in the translate. Discarding the fixed finite $D$ decreases this count by at most $|D|$. This step is essential: weighted zero counts cannot themselves be substituted for distinct interpolation sites.

The graph bound has a useful integer refinement. For any positive integer $k$ one has $1/k\ge(3-k)/2$ (equivalently $(k-1)(k-2)\ge0$). Consequently the same random-order argument also gives an independent set of at least $(3N-P_J)/2$. Put $r=W/H\ge1$. On the bounded range $1\le r\le3/2$, the two bounds give in particular
$$
 \frac{\#\{\text{separated distinct sites}\}}{LH/(2\pi)}
 \ge \frac12\left(3r-\frac{Ar^2+C}{q_*}\right)-o(1).
$$
At $q_*=1$ the concave quadratic on the right takes its minimum at $r=1$, not $3/2$. For $r\ge3/2$, use the Cauchy bound from (8), whose main ratio is at least $q_*\,9/(9A+4C)$. At $q_*=1$ this is strictly greater than $(3-\lambda)/2$. These strict comparisons can be seen with the rigorous enclosures $1.00<A<1.02$ and $0.31<C<0.34$ (then the endpoint at $3/2$ exceeds $0.93$, the Cauchy ratio exceeds $0.85$, and $(3-\lambda)/2<0.845$). For example put $u=1/\sqrt2$, $s=\sin u/u$ and $v=\cos u$, so $A=(1+sv)/(2s^2)$ and $\lambda=1/2+v/s$; alternating Taylor bounds through degrees six and eight in $u$ give these enclosures. Thus for any $\varepsilon>0$, by taking $\beta>0$ sufficiently small and $L$ large we obtain uniformly in the translate
$$
 \#\{\text{separated distinct survivors}\}
 \ \ge\left(\frac{3-\lambda}{2}-\varepsilon\right)\frac{LH}{2\pi}.\tag{8a}
$$
This integer improvement is the analogue of the familiar distinct-site consequence of the diagonal multiplicity estimate [3]. It uses labelled close-pair degrees, not an assumption that all zeros are simple.

# Jensen at a real maximum: the upper slope

Write $c_*=(3-\lambda)/2$. Fix $\alpha>2/c_*$ and choose $2/c_*<\alpha_0<\alpha$. Choose $\eta,\beta,\varepsilon>0$ sufficiently small that $(c_*-\varepsilon)(1-\eta)\alpha_0/2>1+\kappa$ for some $\kappa>0$, using (8a). The choices are made in that order; no estimate needs uniformity as the fixed parameters tend to zero. For bandwidth $B\to\infty$, let $L=e^{\alpha_0B}$ and $R=e^{\alpha B}$. By (8a) every interval of length $L$, after removing fixed collars of length $1$ at the endpoints, contains at least
$$
 n=\left\lfloor (1+\kappa)BL/\pi\right\rfloor
$$
distinct survivors separated by more than $\beta/H$ (decrease $\kappa$ slightly if needed). Here $H=(1-\eta)\log(L-2)$ is used for the inner interval; successive collars ensure global separation. All constants are independent of the interval location.

For any admissible nonzero $F$ let $M=\sup_{\mathbb R}|F|>0$; a real maximizer $x_*$ exists since $F$ decays at infinity. The bound $|F(x+iy)|\le M e^{B|y|}$ follows by applying the bounded analytic maximum principle to $e^{iBz}F(z)$ in the upper half-plane and $e^{-iBz}F(z)$ in the lower: compact support gives boundedness there.

Set $K=\lfloor R/L\rfloor$. On each side of $x_*$ choose $n$ separated surviving nodes from each consecutive length-$L$ interval up to distance $KL$, with the endpoints excluded as above. Write the resulting $N=2Kn$ ordered nodes as $s_j$. Then $N\asymp BR$, pairwise separation at least $\beta/H$, and
$$
 \sum_{j=1}^N\log\frac{R}{|s_j-x_*|}
 \ \ge\ 2n\sum_{\ell=1}^{K}\log\frac{K}{\ell}
 \ =\ (2-o(1))n K
 \ \ge\ \frac{2(1+\kappa/2)}{\pi}BR .                            \tag{9}
$$
This uses Stirling and $K\to\infty$, so endpoints do not alter the leading coefficient. Every $|F(s_j)|\le\sqrt{E_s}$ since every multiplicity is at least one.

Let $P$ be the Lagrange polynomial of degree at most $N-1$ taking the values $F(s_j)$ at the selected nodes. On $|z-x_*|\le R$ each numerator factor has modulus at most $2R$; the denominators are bounded below by the products $(\beta/H)^{N-1}(j-1)!(N-j)!$. Thus
$$
 |P(z)|\le\sqrt{E_s}\frac{(4RH/\beta)^{N-1}}{(N-1)!}
           \le\sqrt{E_s}\exp(C_\alpha BR).                      \tag{10}
$$
The latter uses $H\asymp B$, $N\asymp BR$. Suppose $\sqrt{E_s}\le(M/2)\exp(-C_\alpha BR)$, taking a larger constant if appropriate. Then $G=F-P$ vanishes at all selected nodes, has $|G(x_*)|\ge M/2$, and on the radius-$R$ circle $|G(x_*+Re^{i\theta})|\le(3M/2)e^{BR|\sin\theta|}$. Jensen's formula bounds the left-hand side of (9) by
$$
 \log3+\frac{2}{\pi}BR,
$$
a contradiction for sufficiently large $B$. Jensen is valid even if there are additional zeros on the circle, by radial limits, or directly since every selected node lies strictly inside. Therefore $E_s/M^2\ge\frac14\exp(-2C_\alpha BR)$ and $E_D\le M^2\sum_{d\in D}m_d$. Uniformly for all packets,
$$
 L_D(B)\ge \big[1+4(\textstyle\sum_{d\in D}m_d)\exp(2C_\alpha B e^{\alpha B})\big]^{-1}.
$$
Taking logarithms twice and then $\alpha\downarrow2/c_*=4/(3-\lambda)$ gives the upper bound in (1). The strict excess over the Jensen coefficient comes from two sides of the real line, $2n/L>2B/\pi$. One cannot let the separation or the density margin depend on $B$ in this argument without rechecking the constants. The argument does not require the maximizer to have bounded height and does not treat the spectrum as simple.

# What the pair estimate cannot distinguish

For the specific family of tests above, two apparent improvements are already ruled out. Neither statement gives a lower bound for the true zeta slope.

First, the cosine $b$ uniquely minimizes
$$
 \Phi(b)=\int_I b(x)^2\,dx+\iint_{I^2}|x-y|b(x)b(y)\,dx\,dy,\qquad I=[-1/2,1/2],
$$
over real $b\in L^2(I)$ with $\int_I b=1$. The argument in (3) makes the first variation vanish. For a real mass-zero perturbation $g$, put $G(x)=\int_{-1/2}^x g$. The derivative of $\int |x-y|g(y)\,dy$ is $2G(x)$ almost everywhere; both endpoint values of $G$ are zero. Integration by parts gives
$$
 \Phi(b+g)-\Phi(b)=\int_I g^2-2\int_I G^2.
$$
Cauchy--Schwarz on the left and right intervals gives $|G(x)|^2\le\min(x+1/2,1/2-x)\int_I g^2$. The tent function on the right integrates to $1/4$. Thus $\Phi(b+g)-\Phi(b)\ge\frac12\int_I g^2$ and equality of the functional values forces $g=0$. In particular, changing the autocorrelation generator alone cannot lower $A+C$ in the unit-support class with this normalization.

Second, suppose only $N$ labels and an ordered closed-pair budget $P/N\to\lambda\in[1,2]$ are known. Take $k$ disjoint pairs and $N-2k$ singletons, where $k/N\to(\lambda-1)/2$. Then $P=N+2k$ and the largest independent set has size $N-k$, exactly $(3N-P)/2$. This can even be represented by labels placed at identical or well-separated real sites; it is an example for the abstract counting step, not a model asserted for the zeta zeros. Sharper density conclusions require additional evidence about the sites or a different test, rather than a different rounding of the same two counts.

# Remaining questions and scope

The numerical gap $[2,2.39162829\ldots]$ is smaller than the earlier order-only estimate but still genuine. Improving or bypassing the separated-density loss in (8a) is the central remaining issue. The local weighted pair estimate controls close pairs, not the exact number of distinct sites or full multiplicity-free Nyquist density. No conclusion of the form $\log(1/L_D(B))\sim2\pi e^{2B}$ follows. The proof makes no claim about all complex nodes without RH, projected real ordinates without RH, simple-only sampling, growing target sets, or N-wave flows.

# Sources

1. [Theta-kernel fixed-target interpolation, v0.1.68](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.68) (lower slope).
2. E. Carneiro, V. Chandee and M. B. Milinovich, [A note on the zeros of zeta and L-functions](https://arxiv.org/abs/1503.00955), Lemma 4 (explicit formula); §1 and Lemma 3 (zero count).
3. J. B. Conrey, A. Ghosh and S. M. Gonek, [Simple zeros of the Riemann zeta-function](https://sas.rochester.edu/mth/people/faculty/gonek-steve/assets/pdf/simplezeros.pdf), introduction (records the Montgomery--Taylor diagonal constant $2-\lambda$ as the simple-zero proportion bound). Our uniform translated estimate is proved separately.

Independently AI-audited research draft. The proof is conditional on RH; finite verification checks do not establish its asymptotic claims. No external peer review.
