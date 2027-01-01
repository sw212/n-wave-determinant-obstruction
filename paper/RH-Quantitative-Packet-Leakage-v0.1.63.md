---
title: "A quantitative leakage floor for packets sampled at zeta zeros"
subtitle: "Static scalar calibration, conditional on the Riemann hypothesis"
date: "1 January 2027"
---

# What changes when the spectrum is arithmetic?

Qualitative counts on every fixed window imply positive leakage at fixed bandwidth, but do not imply any large-bandwidth lower rate across abstract spectra. For the actual ordinates of the Riemann zeta function one can do better, conditional on the classical Riemann hypothesis (RH). The extra arithmetic input is a bound uniform in height for a window whose length shrinks with bandwidth.

Let $F(t)=\int_{-B}^B f(u)e^{itu}\,du$, with $f$ smooth and compactly supported, and $B>0$. Thus $B$ is the **half-width** in time and the Fourier convention uses angular frequency. Let $\Lambda$ be the set of distinct ordinates of all nontrivial zeta zeros, reflected in zero, each carrying its positive multiplicity $m_t$ (each signed ordinate counted just once with this weight). Fix a nonempty finite set $D\subset\Lambda$, for instance one conjugate pair. Set
$$
 L_D(B)=\inf_F\frac{\sum_{t\in\Lambda\setminus D}m_t|F(t)|^2}
 {\sum_{t\in\Lambda}m_t|F(t)|^2},
 \qquad \ell_3(x)=\log\log\log(\max\{x,\exp(\exp(e))\}).
$$
The infimum uses only packets of positive finite total energy. Decay and the zeta zero count give finiteness for the stated smooth packets. Complex inputs are allowed; the same lower bound holds for real signed inputs. Time translation only changes the phases on the real axis.

**Theorem.** Under RH, for fixed $D$ and $B\to\infty$,
$$
 \ell_3(1/L_D(B))\le B+O_D(1).
$$
In particular its ratio to $B$ has limsup at most one. A packet with leakage at most $\varepsilon$ therefore requires half-width at least $\ell_3(1/\varepsilon)-O_D(1)$ as $\varepsilon\downarrow0$. This is a **necessary** support bound, not a reconstruction procedure. Three logarithms make it very weak; the leading coefficient is not claimed to be sharp for zeta. No numerical threshold for the asymptotic is supplied. The elementary certificate below instead gives explicit constants once a tail spacing and its starting height are known.

# Turning exterior coverage into a finite-band certificate

Let a locally finite real spectrum carry positive integer masses and contain $D\subset[-R,R]$. Suppose every **closed** interval of length $h$ contained in either exterior ray meets a surviving node. For any extra bandwidth $b>0$ with $(B+b)h<\pi$ put
$$
 N=\lceil 2R/h+2\rceil+1,\qquad
 C=\sec((B+b)h/2)\left(\frac{2\pi e}{b h}\right)^{2N}.
$$
Then every finite-energy packet as above has leakage at least
$$
 (1+m(D)C^2)^{-1},\qquad m(D)=\sum_{d\in D} m_d.
$$
Only actual samples enter the leakage. The following added nodes are a device for bounding one coordinate and can differ for different $d$.

For a fixed $d\in D$, add the $2N$ nodes $a=d\pm(j+1/2)h$, $0\le j<N$. Their closed radius-$h/2$ cells cover $[d-Nh,d+Nh]$, which contains $[-R-h,R+h]$. Farther out, apply the exterior assumption to the interval centered at the evaluation point. The union of added and surviving nodes is thus an $h/2$-net on the whole real axis, with no separation hypothesis. Define
$$
 P_d(t)=\prod_a\sin\left(\frac{b(t-a)}{2N}\right).
$$
This bounded real trigonometric polynomial uses bandwidth at most $b$, vanishes at all added nodes and has modulus at most one on the real line. At $t=d$ each absolute argument is below $bh/2<\pi/2$. Using the secant lower bound $\sin u\ge 2u/\pi$ on $[0,\pi/2]$ and $\prod_{j=0}^{N-1}(j+1/2)\ge 2^{-N}N!\ge (N/(2e))^N$, one obtains
$$
 |P_d(d)|\ge\left(\frac{b h}{2\pi e}\right)^{2N}.
$$
Olevskii and Ulanovskii's cosine sampling bound (Theorem 3, reference below) says that a bounded entire function of type $\sigma$ has real-axis supremum at most $\sec(\sigma h/2)$ times its supremum on an $h/2$-net when $\sigma h<\pi$. Apply it to $FP_d$, of type at most $B+b$. The added nodes contribute zero, so
$$
 |F(d)|\le C \sup_{t\in\Lambda\setminus D}|F(t)|.
$$
The squared supremum is bounded by the surviving energy since each surviving weight is at least one. Squaring, multiplying by $m_d$, summing over $D$, and dividing by total energy proves the certificate. If there are no surviving samples of nonzero amplitude, the bound forces zero total energy. This argument needs neither a uniform spacing between distinct nodes nor a common bound on the derivatives of the input profiles.

# Arithmetic coverage under RH: the two frequency conventions

We use the uniform intermediate estimate in Carneiro, Chandee and Milinovich's proof of Theorem 1 (reference below, §3 pp. 4–5). For $t\ge10$, $\Delta\ge1$, RH gives
$$
 |S(t)|\le \frac{\log t}{4\pi\Delta}+C_0 e^{\pi\Delta}.
$$
Here $\Delta$ is in the paper's cycles-per-unit convention, not the angular half-width of our packet. This bound precedes their optimization in $\Delta$; the argument at ordinates is defined by the mean of the two lateral limits. Their zero-counting formula is
$$
 N_\zeta(t)=\frac{t}{2\pi}\log\frac{t}{2\pi}-\frac{t}{2\pi}+\frac78+S(t)+O(1/t).
$$
Take $h=\pi/(B+1)$, $b=1/2$, and $\pi\Delta=B+2$, for large $B$. Subtraction at $t+h$ and $t$, using **both** endpoint errors, yields uniformly for $t\ge10$,
$$
 N_\zeta(t+h)-N_\zeta(t)
 \ge \frac{\log t}{2}\left(\frac1{B+1}-\frac1{B+2}\right)-C_1 e^{B+2}.
$$
Indeed the main increment is $h\log(t/(2\pi))/(2\pi)+O(h^2/t)$; replacing $\log(t+h)$ by $\log t$ costs $O(h/t)$ before division by $4\pi\Delta$. The constants lost in these replacements are bounded independently of large $B,t$. A positive lower bound ensures at least one ordinate in the **closed** window, even under the endpoint half-weight convention. No simplicity statement is needed.

Choose $K$ absolute sufficiently large. With $R=\exp(K(B+2)^2 e^{B+2})$ the displayed bound is positive for every $t\ge R$. By reflection there is the same coverage on the negative ray. For fixed $D$, take $B$ large enough that all deleted points lie strictly inside $(-R,R)$. This establishes the required exterior coverage without assuming an oracle for low zeros. Discarding the entire center makes the constant much worse than one should expect for the real spectrum.

Now $N=O(BR)$, $\log(2\pi e/(bh))=O(\log B)$ and $\sec((B+b)h/2)=O(B)$ since the distance to $\pi/2$ is $\pi/(4(B+1))$. The certificate gives
$$
 \log(1/L_D(B))=O_D(B R\log B),\qquad
 \ell_3(1/L_D(B))\le \log\log R+o(1)=B+2\log B+O(1).
$$
This already proves the leading-coefficient bound. Positivity at each fixed bandwidth follows by nesting the supports, using any sufficiently large bandwidth in the certificate. Thus accuracy tending to zero forces $B\to\infty$. No optimizer is assumed.

# A centered explicit-formula test removes the logarithmic correction

The preceding argument, on its own, gives $B+2\log B+O(1)$. A test chosen for the short window gives $B+O(1)$. Set $s=B+2$, $a=\pi/(2s)$ and $l=h/2=\pi/(2(s-1))$. Let $g(u)=\cos(au)$ on $[-s,s]$ and zero otherwise. It is continuous at the endpoints, with bounded weak derivative and no boundary atoms. Define
$$
 G(z)=\int_{-s}^s g(u)e^{izu}\,du
     =\frac{2a\cos(sz)}{a^2-z^2},\qquad H(z)=(l^2-z^2)G(z)^2.
$$
The singularities at $\pm a$ are removable. For real $x$ outside $(-l,l)$, $H(x)\le0$. Plancherel, with $\|g\|_2^2=s$ and $\|g'\|_2^2=a^2s$, gives
$$
 \int H(x)\,dx=2\pi s(l^2-a^2)\asymp s^{-2},\quad
 \int |H(x)|\,dx\le2\pi s(l^2+a^2)=O(s^{-1}).
$$
The signed integral is **positive**; here $s\ge6$ and all comparison constants below are absolute.

Use the explicit formula of Carneiro, Chandee and Milinovich, Lemma 4, (3.1), with $H_T(z)=H(z-T)$, $T\ge10$. This test is entire and decays as $O_{s,T}((1+|\Re z|)^{-2})$ on the required strip. Its gamma integral is
$$
 \frac{\log T}{2\pi}\int H+O(s^{-1}).
$$
Indeed $A(v)=\Re(\Gamma'_{\mathbb R}/\Gamma_{\mathbb R})(1/2+iv)=\tfrac12\log T+O(1)$ for $|v-T|\le T/2$ by Stirling, while $|A(v)|\ll\log(2+|v|)$ everywhere. On the complementary region $|x|=|v-T|>T/2$, the rational expression for $G$ gives $|H(x)|\ll1/(s^2x^2)$, so the error there is $O(\log T/(s^2 T))$. The two pole terms at $z=\pm i/2$ in $H_T$ contribute $O(e^s/(s^2 T^2))$ by the same rational formula and $|\cos(s(\pm i/2-T))|\le e^{s/2}$.

For the prime sum write $\xi=2\pi\eta$ for angular frequency; the explicit formula evaluates at $\xi=\pm\log n$. The autocorrelation identity gives
$$
 \widehat H(\xi/(2\pi))=2\pi\int_{\mathbb R}\big[l^2g(u+\xi)g(u)-g'(u+\xi)g'(u)\big]du .
$$
Translation of $H$ only adds a phase. The overlap of the two intervals has length $(2s-|\xi|)_+$. The integrand has size at most $l^2+a^2$, hence $|\widehat H(\xi/(2\pi))|\ll(2s-|\xi|)_+/s^2$. Keeping this vanishing at the end of the frequency band matters. Indeed Chebyshev's bound $\sum_{n\le X}\Lambda(n)\ll X$ gives
$$
 \sum_{\log n\le2s}\frac{\Lambda(n)}{\sqrt n}(2s-\log n)
 \ll e^s\sum_{j\ge0}(j+1)e^{-j/2}\ll e^s .
$$
Group terms by $j=\lfloor 2s-\log n\rfloor$: within the shell use $n^{-1/2}\le e^{-s+(j+1)/2}$ and sum the masses up to $e^{2s-j}$. Thus the total prime error is $O(e^s/s^2)$. Under RH the zero side is $\sum_\gamma m_\gamma H(\gamma-T)$ over distinct real signed ordinates. The main term and error bounds imply this sum is strictly positive when $\log T\ge K e^s$ for a sufficiently large absolute $K$. Some zero therefore lies in the open interval $(T-l,T+l)$. The sign argument would not be valid at nonreal arguments without RH.

Taking $R=\exp(K e^{B+2})$ now supplies all required exterior windows, by applying the test at each window midpoint. The same covering calculation yields $\ell_3(1/L_D(B))\le B+O_D(1)$, as asserted. Inverting the inequality gives the necessary width $B\ge\ell_3(1/\varepsilon)-O_D(1)$. This uses the positive integral, the frequency-edge taper and the decay of the pole terms together. A gap on a thinned subsequence is not tested by this formula.

# What can be sharp without number theory?

If $Bh=\beta\in(0,\pi)$ is fixed and one knows only that the exterior is covered from radius $R$, an exponential loss in $BR$ cannot generally be removed. The certificate gives $L\ge\exp[-O_\beta(1+BR)]$ for one target of mass one, taking $b$ proportional to $B$ with $(B+b)h<\pi$. For a matching abstract example use a synthetic spectrum consisting of the target at the origin and the two unit-weight grids $\pm(R+jh)$, $j\ge0$. For $BR\ge8$ set $k=\lfloor BR/4\rfloor$. Use
$$
 F(t)=U(t)\operatorname{sinc}(Bt/(2k))^k,\qquad \operatorname{sinc}z=\sin(z)/z,
$$
where $U$ is the transform of a smooth real even nonnegative bump of integral one supported in $[-B/2,B/2]$. Convolution with $k$ boxes of half-width $B/(2k)$ gives a smooth real even profile in $[-B,B]$ and $F(0)=1$. On either exterior grid,
$$
 \sum_{j\ge0}|F(R+jh)|^2\le
 \left(\frac{2k}{BR}\right)^{2k}\left(1+\frac{R}{h(2k-1)}\right).
$$
This is the integral comparison for a decreasing power tail; $|U|\le1$. The first factor is at most $4^{-k}$ and the second stays bounded at fixed $\beta$. Leakage is at most twice the displayed bound. Thus the worst log cost is of order $BR$ in this exterior-only class. The example changes with the hole and is not an arithmetic spectrum; it does not establish optimality of the zeta triple logarithm.

# Scope and sources

The scalar finite-packet calibration compares finite interpolation with concentration of the **entire** sampled energy on a fixed pair. A half-energy convention cancels in the ratio. This result applies to **all** Riemann ordinates counted with multiplicity under the classical RH. It is not a bound for thinning the surviving samples to simple ordinates, a uniform result over moving target sets, an Artin-level theorem, an unconditional assertion about the critical line, or a change to the N-wave evolution or its determinant obstruction. The qualitative window count used in the previous companion has no comparable uniform control on shrinking windows, so the abstract no-rate example and the present theorem are consistent.

- E. Carneiro, V. Chandee and M. B. Milinovich, [*A note on the zeros of zeta and L-functions*](https://arxiv.org/pdf/1503.00955v1), §1 zero count and Theorem 1, §3 proof before the choice of $\Delta$. Lemma 4, equation (3.1), supplies the translated explicit formula for the stronger estimate; Chebyshev’s prime-power bound suffices to control its finite prime sum.
- A. Olevskii and A. Ulanovskii, [*On Beurling's sampling theorem in real Euclidean space*](https://arxiv.org/pdf/1106.0576), Theorem 3; Lemma 1 gives the one-dimensional cosine comparison.
- [OpenAI, The arithmetic tensor curve, IV](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.pdf), §7 equations (7.1)–(7.2): motivation for the packet and counting hypotheses, not a proof of RH in this note.
- [N-wave v0.1.61](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.61) and [v0.1.62](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.62): fixed-band leakage and the limitation of a qualitative counting law, respectively.

The accompanying script tests exact geometry and factorial inequalities, numerical trigonometric constants, the arithmetic margin, and the synthetic grid tail. It does not test RH, count the actual infinite spectrum, certify a usable numerical threshold or establish novelty.
