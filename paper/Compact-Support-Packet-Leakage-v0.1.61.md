---
title: "Compact-support leakage in finite-packet N-wave calibrations"
subtitle: "A companion to §§22–25 of the finite-separability study"
date: "1 January 2027"
---

# Finite matching is not full-energy isolation

The finite-packet lift in §§22–23 of the N-wave study allows calibration using finitely observed coordinates. It does not claim that the unobserved coordinates have negligible collective energy. Here is an obstruction to that stronger property. At fixed compact time width on one finite arithmetic level, a real signed profile cannot approximate a nonzero target supported on finitely many spectral pairs in the full packet energy norm. A fixed positive fraction of squared distance remains, uniformly in which finitely many coordinates are chosen if their number is bounded. The same obstruction applies to positive profiles. It is a static sampling statement, not an obstruction to finite matching, a conservation result or a new minimal spatial site count.

**Setup.** For the finite Galois group $G$, the edge packet is the matrix-valued Fourier transform of the balanced seam in the time coordinate and Fourier coefficient in the group coordinate. In formulas,
\[
 A(\rho,t)=\int_{\mathbb R\times G} e^{(1/2+it)u}p(u,g)\rho(g)^{-1}\,du\,dg,
 \qquad E(A)=\tfrac12\sum_{\rho,t}m_\rho(t)\|A(\rho,t)\|_{\rm HS}^2 .
\]
The weights are the ordinary multiplicities. A real profile relates $(\rho,t)$ to $(\bar\rho,-t)$. The factor one half is global and does not change a relative best-approximation or sampling bound. The only arithmetic input is the positive, two-sided fixed-window law (1) below, for each of the finitely many group representations at this level. ATC IV equation (7.2) attributes this to ATC I Corollary 15.2 and the harmonic realization of II Theorem 22.3. These are cited upstream inputs, not independent certifications of the upstream arithmetic program. A count on long intervals alone is insufficient.

# A sampling theorem with arbitrary finite erasures

Let $\mu=\sum_{\tau\in\Lambda}m_\tau\delta_\tau$ be a positive locally finite counting measure on the real line; distinct ordinates are indexed once, with positive integer mass. Assume for *each fixed* $h>0$ that
\[
 {\mu([x,x+h])\over \log|x|}\longrightarrow c h\quad (|x|\longrightarrow\infty),\qquad c>0. \tag{1}
\]
No rate in $h$ is assumed. In ATC IV (7.2), $c=\dim\rho/(2\pi)$ for each fixed type in the stated normalization. The dimension factor is in the count, not an extra weight multiplying the seam energy. Put $w(x)=\log(e+|x|)$. Use $PW_B$ for Fourier transforms $F(x)=\int_{-B}^B f(u)e^{ixu}\,du$, $f\in L^2[-B,B]$, and put $H_B=PW_B\cap L^2(w\,dx)$. Translation of a profile in time multiplies $F$ by a unit-modulus phase on the real axis, so only the support length $2B$ matters.

**Theorem 1.** For $B>0$ and every integer $r\ge0$ there are $a_r>0$ and $A<\infty$, depending on $B,\mu,r$, such that for every deletion set $D\subseteq\Lambda$ of size at most $r$ and every $F\in H_B$,
\[
 a_r\int w|F|^2 \le \sum_{\tau\notin D}m_\tau |F(\tau)|^2
 \le \sum_{\tau}m_\tau |F(\tau)|^2\le A\int w|F|^2. \tag{2}
\]
Whole multiplicities at deleted points are removed. Moreover $w(t)|F(t)|^2\le C_B\int w|F|^2$ for every real $t$. In particular the maximum fraction of the total energy at a single node $t\in\Lambda$ is $O_{B,\mu}(m_t/w(t))=o(1)$ at infinity, uniformly over profiles.

**Proof.** (1) implies $\sup_{|t|\ge R}m_t/w(t)\to0$: apply the upper estimate in a fixed interval of length $h$ containing $t$ and then take $h\downarrow0$. Thus (1) remains valid, uniformly in $|D|\le r$, for the remaining measure $\nu=\mu|_{\Lambda\setminus D}$. Endpoint conventions do not affect this argument.

Choose a Schwartz kernel $K$ whose Fourier multiplier is a smooth compact cutoff identically one on $[-B,B]$. Then $F=K*F$, $F'=K'*F$. The weight satisfies $w(x)/w(y)\le 1+\log(1+|x-y|)$: use $e+|x|\le(e+|y|)(1+|x-y|)$ and $w\ge1$. Weighted Young and Cauchy–Schwarz therefore give
\[
 \int w|F'|^2\le C_B\int w|F|^2,\qquad
 w(t)|F(t)|^2\le C'_B\int w|F|^2.
\]
For example move $\sqrt{w(x)}$ inside the convolution at the cost of $\sqrt{1+\log(1+|x-y|)}$ on the kernel; its $L^1$ norm gives the derivative estimate and its $L^2$ norm gives point evaluation.

Partition into half-open cells $J=[jh,(j+1)h)$, $0<h\le1$, writing $w_J=w(jh)$. Weights on a cell differ by a universal factor. For $J$ sufficiently far out (how far may depend on $h,r,\mu$), (1) gives
\[
 (c/2) h w_J\le\nu(J)\le\mu(J)\le 2 c h w_J .
\]
The comparison constants here do not deteriorate as $h$ shrinks; only the far-out threshold does. For $x,t\in J$, $|F(x)|^2\le2|F(t)|^2+2h\int_J|F'|^2$. Integrate first over $t$ against $\nu/\nu(J)$ and then over $x$ on $J$. Summing over the far cells gives
\[
 \int_{\rm far} w|F|^2\ \le C_c\sum_{\tau\notin D} m_\tau |F(\tau)|^2
           +C h^2\int w|F'|^2 .
\]
In the reverse direction, average over $x$ uniformly and sum over the samples to bound the full far sample sum by $C_c(\int w|F|^2+h^2\int w|F'|^2)$. The finitely many near atoms satisfy the point-evaluation bound. This proves the full upper bound. Choose $h$ so the derivative error in the first bound is at most $\frac12\int w|F|^2$. A fixed compact interval $J_0$ covers the remaining cells, uniformly in $D$. We obtain
\[
 \int w|F|^2\le C\left(\sum_{\tau\notin D}m_\tau |F(\tau)|^2+\int_{J_0}w|F|^2\right). \tag{3}
\]

Suppose the lower bound in (2) fails. Choose normalized $F_n$ of weighted norm one with surviving sum tending to zero and $|D_n|\le r$. Their inverse transforms are bounded in $L^2[-B,B]$. A weakly convergent subsequence gives an entire limit $F$, with uniform convergence on compact sets by the Fourier integral and its uniform derivative bound there. A diagonal subsequence makes every node's membership in $D_n$ eventually constant; at most $r$ nodes are eventually deleted. The limit vanishes at all remaining nodes. For each fixed $\epsilon>0$, arbitrarily far consecutive cells of length $\epsilon$ have positive mass; using alternate cells yields at least $T/(2\epsilon)-O_\epsilon(1)$ **distinct** positive nodes below $T$. After removing finitely many nodes this count divided by $T$ still tends to infinity. A nonzero Fourier transform of an $L^2[-B,B]$ function has at most $O(T)$ zeros in a disk of radius $T$ by Jensen's formula centered at a point where the transform is nonzero, using its exponential-type bound. Hence $F=0$. The compact integral in (3) tends to zero, a contradiction. This proves (2) and the pointwise energy assertion. No unquantified compactness of an infinite-dimensional unit sphere is being used.


# From scalar samples to pairs

Every matrix entry, after a common time translation of its balanced profile to $[-B,B]$, satisfies the scalar theorem; translation contributes only a unit-modulus phase to its sample. Sum entrywise, divide by two and take the worst ratio over the finitely many types on the level. Erasing at most $s$ full conjugacy orbits deletes at most $2s$ *distinct* ordinates of any type. For the orthogonal coordinate projector $P_D$ onto those orbits, (2) gives
\[
 \|P_D x\|^2\le(1-a_{2s}/A)\|x\|^2
\]
in the full packet-energy norm, for all such compact-profile images $x$ and on their norm closure. One may replace the right-hand constant by the optimal $\eta_D=\|P_D|_{R_B}\|^2$. No simplicity of zeros, extra representation dimension in the energy, or common Sobolev bound is assumed.

# Consequence for the N-wave finite-packet calibration

Write $R_B$ for the closed sample range in the full energy space (or its signed smooth-profile closure). Let $P_D$ project onto any fixed finite set of paired blocks. For all $x\in R_B$, Theorem 1 yields $\|P_Dx\|^2\le\eta_D\|x\|^2$ with $\eta_D<1$ uniformly at fixed cardinality. Whenever a compact input matches energy $Q$ on those coordinates its unprescribed energy is at least $(\eta_D^{-1}-1)Q$ (for $\eta_D>0$). More strongly, for every full-space target $y=P_Dy$ one has
\[
 \inf_{x\in R_B}\|y-x\|^2=\|y\|^2-\|P_{R_B}y\|^2\ \ge\ (1-\eta_D)\|y\|^2.
\]
Indeed $\|P_{R_B}P_D\|=\|P_D P_{R_B}\|\le\sqrt{\eta_D}$. The relative best bound for the most approximable unit target in $D$ is exactly $1-\|P_D|_{R_B}\|^2$. For support intervals with moving centers, the same inequalities hold uniformly before taking the infimum over centers. The estimate also applies pointwise to compact variations of a profile about a fixed baseline.

Thus matching a finite selection of packets, as in N-wave §§22–23, does not approximate a nonzero one-pair calibration slice in full packet energy at a fixed compact time width. Decaying lifts, weighted coordinate neighborhoods and increasing support in §§24–25 are not contradicted. The previous conservation proof, minimal spatial site count, sign law and independence of the arithmetic selector are unchanged.

# Sources and scope

* OpenAI, [The arithmetic tensor curve I, Corollary 15.2](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.pdf); [II, Theorem 22.3](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.pdf); [IV, (7.2)](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.pdf). Source snapshot: 31 December 2026 history entry.
* J. A. Sussman, [Arithmetic triangle, §1](https://github.com/jacobalansussman/arithmetic-triangle/blob/560cf559af0fa15aac9987709c09c5e8272128f9/paper/main.tex), for the half-energy and same inverse-representation convention.
* S. Welsh, [N-wave determinant obstruction v0.1.60](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.60), §§22–25.

The estimate concerns exactly the full squared packet norm above; it is not automatically a result for other infinite-coordinate topologies or raw-profile norms. The finite diagnostic reconstructs pair-energy projection and deletion identities on synthetic data. It is not a certificate of a true arithmetic frame bound. No human peer review or original priority for the underlying sampling method is claimed.
