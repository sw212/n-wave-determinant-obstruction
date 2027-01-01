---
title: "How fast can finite-packet calibration leakage vanish?"
subtitle: "A no-rate theorem for the counting hypothesis of the compact-support companion"
date: "1 January 2027"
---

The [v0.1.61 compact-support companion](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.61) proves that a smooth signed time input of fixed support width cannot isolate a pair of spectral coordinates in full packet energy under the logarithmic fixed-window law. For an isolated pair it also constructs profiles with exponentially small leakage as width grows. Can the same counting law supply a converse rate, however weak? **No.**

**Theorem.** Fix $c>0$ and any nonincreasing $g:[1,\infty)\to(0,\infty)$. There is one simple symmetric discrete spectrum $\Lambda$ containing $D=\{-1,1\}$ with
$$
 \#\{t\in\Lambda:0<t\le T\}
   =c(T\log T-T)+C+o(\log T).
$$
Hence $\#(\Lambda\cap[x,x+h])\sim ch\log|x|$ for each fixed $h>0$ on both tails. At every finite half-width $B>0$, the infimum fraction of squared sample energy outside $D$ is positive. Nevertheless that fraction is $o(g(B))$ as $B\to\infty$, even for real, even, smooth signed inputs with support in $[-B,B]$. Along the same widths one can match $F(\pm1)=1$ exactly and have outside *absolute squared energy* $o(g(B))$. Thus allowing a spectrum-dependent positive prefactor does not rescue a universal lower rate. The spectrum depends on $g$, not on $B$.

**Proof.** Use integer positive shells $[R_{n-1},R_n)$ starting at 4 and of length $\ge n+2$. Reflect the resulting nodes and put only $D$ inside $(-4,4)$. On shell $n$ subdivide into cells $[a,a+d_n)$ of length $d_n=2^{-n}$. Write $\Phi(t)=c(t\log t-t)$. Put $m(a)=\lfloor\Phi(a+d_n)\rfloor-\lfloor\Phi(a)\rfloor$ distinct nodes in $(a,a+\delta_n)$ with $0<\delta_n<d_n/4$. Complete cells telescope. At any positive height $T\ge4$ in shell $n$ the error from $1+\Phi(T)-\lfloor\Phi(4)\rfloor$ is at most $2+cd_n\log(T+1)$, regardless of partial-cell placement. This proves the claimed count as $d_n\to0$. Subtract at the endpoints and reflect to get the window law. The same estimate with $d_n\le1$ bounds every unit interval $[k,k+1]$ by $A_c\log(e+|k|)$, with one $A_c$ valid for *all* choices of shells and placements.

At step $n$ all old positive nodes $s\ne1$ form a finite list $S$. Let $U$ be the Fourier transform, in the $e^{itu}$ convention, of a smooth real even unit-integral bump on $[-1,1]$. Write
$$
 P(t)=\prod_{s\in S}\frac{t^2-s^2}{1-s^2},\quad
 H(t)=U(t)\frac{\sin(\pi t/d_n)}{\pi t/d_n},\quad
 F(t)=P(t)\{H(t-1)+H(t+1)\},
$$
using the continuous value at zero. The packet vanishes on all old nontarget nodes and all nontarget $d_n$ lattice sites. It equals one at both targets. Its real even smooth time input has half-width $B_n=1+\pi/d_n$: convolve the bump with the box transform partner of the sinc, modulate by a cosine, then apply the finite differential operator corresponding to $P$. The number of old zeros can be enormous, but differentiation costs no support. There is no common derivative or amplitude budget.

Set $e_n=2^{-n}\min(1,g(B_{n+1}))$. For the already fixed Schwartz function $F$, choose $R_n$ so large that
$$
 A_c\sum_{|k|\ge R_n-1}\log(e+|k|)\sup_{[k,k+1]}|F|^2<e_n/2.
$$
This bounds the entire future tail for every permitted completion, not just for a finite sample. In the current shell every node is within $\delta_n$ of a lattice zero. Its total energy on both sides is at most
$$
 \delta_n^2 A_c\sum_{k\in\mathbb Z}\log(e+|k|)\sup_{[k-1,k+2]}|F'|^2.
$$
The sum is finite. Choose $\delta_n$ so that the product is below $e_n/2$. This finishes the induction. The outside energy at $B_n$ is below $e_n$, and the target energy is two. For $B_n\le B<B_{n+1}$ use the same packet: $e_n/g(B)\le2^{-n}$. At any fixed $B$ the erasure lower sampling inequality of the preceding companion still gives a strictly positive outside fraction. These variable-width upper estimates do not contradict that fixed-width theorem. They also do not contradict the earlier sufficient-width upper estimate for isolated pairs.

**What this changes.** The count strictly separates fixed-width finite-packet calibration from an exactly isolated target, but supplies no universal *necessary support growth rate* for approaching it as accuracy increases. [ATC I, Corollary 15.2](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.pdf) states a count for each fixed translated window, including multiplicities. [II, Theorem 22.3](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.pdf) identifies the harmonic multiplicities, used by [IV, (7.2)](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.pdf). Our simple spectra reproduce this count; they are not realizations of the prime explicit formula, Euler products or actual arithmetic ordinates. No rate for the true arithmetic data has been established or ruled out. No N-wave dynamics, determinant theorem, minimal spatial sample count or nonnegative-input assertion follows.

The accompanying Python check tests finite synthetic counting and cardinal-zero identities, not the infinite construction or any actual arithmetic ordinates. The proof above establishes the infinite result.
