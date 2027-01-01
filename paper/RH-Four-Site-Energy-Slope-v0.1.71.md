---
title: "A span penalty for all consecutive pairs of gaps, and a four-site slope bound"
subtitle: "A self-consistent separation estimate for the translated pair budget"
date: "1 January 2027"
geometry: margin=0.85in
---

# Statement

Assume classical RH. Write $\Gamma$ for all distinct signed real ordinates of the nontrivial zeta zeros, and $m_t$ for their full multiplicities. Erase a fixed finite nonempty $D\subset\Gamma$. For complex $f\in C^\infty_c(\mathbb R)$ supported in $[-B,B]$ and $F(t)=\int f(u)e^{itu}du$, define $L_D(B)$ as the infimum of $\sum_{\Gamma\setminus D}m_t|F(t)|^2/\sum_\Gamma m_t|F(t)|^2$ over packets whose denominator is positive. Write
$$
 \lambda=\frac12+\frac1{\sqrt2}\cot(1/\sqrt2).
$$

**Theorem (conditional on classical RH).** The double-logarithmic slope obeys
$$
 2\ \le\ \liminf_{B\to\infty}\frac{\log\log(1/L_D(B))}{B}
 \ \le\ \limsup_{B\to\infty}\frac{\log\log(1/L_D(B))}{B}
 \ \le\ \frac{2(2-17/2500)}{3-\lambda-6\pi/4000}
 =2.390231400991315\ldots .
$$
The previous upper bound from [S10](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.70) was $2.391511494836518\ldots$. Its proof counted only consecutive triples below a chosen span cutoff and credited the same weight to each of their three pairs. We instead charge every quartet, weight pairs by how often they can recur, and count its contribution in the inequality for the very same maximum separated set. There is no assumption of uniform gaps, zero simplicity, or a particular shape for the maximizing set.

# A block estimate for one-dimensional sites

Use the normalized cosine density $b_0(v)=\sqrt2\cos(\sqrt2 v)/(2\sin(1/\sqrt2))$ on $[-1/2,1/2]$. It is zero off this interval. Write $q(t)=|\int b_0(v)e^{itv}dv|^2$. For $m\ge2$ nondecreasing real sites $u_1,\ldots,u_m$ put
$$
 T_m(u)=\sum_{1\le i<j\le m}\frac{2}{m-(j-i)}q(u_j-u_i),\qquad \sigma=u_m-u_1 .
$$
Suppose $a<2$ and $b\ge0$ satisfy $T_m+b\sigma\ge a$ for every such block. Select any $M\ge m$ separated distinct ordinates in a length-$L$ interval, with one label at each site. Scale their coordinates by $H$. Every unordered pair at index distance $h<m$ appears in at most $m-h$ consecutive $m$-site windows, hence has total coefficient at most two. This is precisely its available ordered-pair weight; higher multiplicities can only increase the unused weight. All these pairs are outside the close pairs when the selected sites have distance strictly greater than the close threshold. The sum of the window spans is at most $(m-1)LH$: each elementary gap occurs in at most $m-1$ windows. Thus the ordered non-close energy $\mathcal P_{\rm far}$ satisfies
$$
 \mathcal P_{\rm far}\ge a(M-m+1)-b(m-1)LH.                        \tag{1}
$$
In the application $a>0$; a negative right side at some parameters is harmless.

# Feed the same maximum set back into the close-pair count

On a translated interval $J$ of length $L$, centre $T$, put $H=(1-\eta)\log L$, $r=\log(e+|T|+L)/H\ge1$ and $V=LH/(2\pi)$. Under RH, [S09](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.69) gives the ordered label-pair energy bound $\mathcal P/V\le Ar^2+C+o(r^2)$, where $A+C=\lambda$, $1<A<1.02$, $.31<C<.34$. The label count satisfies $N/V=r(1+o(1))$. All errors are uniform in $T$ at fixed $\eta>0$. Join labels with distance at most $\beta/H$ and include self pairs in the ordered close count $P$. Let $M$ be the maximum size of an independent label set, and $q_*=\min_{|t|\le\beta}q(t)$. All labels at one site form a clique. Caro--Wei and the reciprocal bound $1/k\ge(3-k)/2$ on the integer closed degrees give $M\ge(3N-P)/2$. The prior density estimate guarantees $M\ge m$ for all large $L$. Combining (1) with $q_*P+\mathcal P_{\rm far}\le\mathcal P$ gives
$$
 (2q_*-a)M \ \ge\ 3q_*N-\mathcal P-b(m-1)LH-a(m-1).             \tag{2}
$$
This is where using the same $M$ matters: the non-close budget grows with $M$ and appears on the left after elimination. There is no iterative selection argument. Choose $\beta$ small, independently of $L$, so $2q_*>a$. In the bounded range $1\le r\le 3/2$, the right side divided by $V$ tends, up to fixed $q_*$ and uniform $o(1)$ errors, to $3q_*r-Ar^2-C-2\pi b(m-1)$. At $q_*=1$ its minimum is at $r=1$ since the difference between its endpoint values is $3/2-5A/4>0$ and the function is concave. For $r\ge3/2$ retain the earlier Cauchy bound $M/V\ge (1-o(1))q_*\,9/(9A+4C)$. The limiting right side exceeds $0.85$. Thus for either pair of constants listed below, whose
$$
 c_m=(3-\lambda-2\pi b(m-1))/(2-a)
$$
is strictly less than $0.85$, every translate has $M/V\ge c_m-\varepsilon$ for fixed sufficiently small $\beta$ and all large $L$. The distinct finite erasures remove at most $|D|$ selected sites; this does not change $c_m$. S09's separated Jensen/interpolation converse now applies with $c_m$ replacing $(3-\lambda)/2$: for any $\alpha>2/c_m$ take an intermediate $\alpha_0$, small fixed $\varepsilon,\eta,\beta$ and length $L=e^{\alpha_0B}$. Every tile contains more than $BL/\pi$ separated surviving sites (with fixed endpoint collars). The Jensen contradiction at radius $e^{\alpha B}$ therefore yields an upper slope $2/c_m$. The lower bound 2 is unchanged.

# Two global affine certificates

The following two inequalities hold for all ordered real sites, with no upper bound on the span:
$$
 \begin{array}{c|c|c|c}
 m & a & b & 2/c_m \\ \hline
 3 & 2/625 & 1/6250 & 2.390675668978637\ldots\\
 4 & 17/2500 & 1/4000 & 2.390231400991315\ldots
 \end{array}
$$
Each row asserts $T_m+b\sigma\ge a$. At three sites the weights are $1,1,2$ on successive gaps and their sum. At four they are $2/3$ on each of the three single gaps, $1$ on each of the two consecutive sums, and $2$ on the full span. In both cases $\sigma\ge32$ makes the claim immediate. For smaller spans we give a reproducible exact rational interval proof. No minimization over a finite set of points is substituted for the full compact problem.

For $c=\sqrt2$, $k=c\tan(c/2)$, the real Fourier transform $F_0$ of $b_0$ is
$$
 F_0(t)=2\big[t\sin(t/2)/k-\cos(t/2)\big]/(t^2-2).
$$
The apparent pole is removable; the rational expression is only evaluated above 3. Partition $[0,32]$ into 8,192 **closed** cells of width $1/256$. On cells ending at or below 3, at least half the mass of even decreasing $b_0$ lies at $|v|\le1/4$. There $\cos(tv)\ge1-(3/4)^2/2$, and on the rest $\cos(tv)\ge\cos(3/2)>0$. Thus $F_0(t)\ge[1-(3/4)^2/2]/2$. On every other cell, evaluate the rational expression at the midpoint. Alternating Taylor bounds for $\sin(u)/u$ and $\cos(u)$ at $u=1/\sqrt2$ through indices 9 and 10 enclose $k$. For midpoint sine and cosine use outward-rounded integer terms at scale $10^{25}$, summing through index 31 and bounding the tail by the first omitted absolute term (the subsequent ratios are below one for $0\le t/2\le16$). All extrema of the midpoint rational enclosure occur among its interval endpoints because $k$ is positive and the denominator fixed. If the enclosure gives $|F_0|\ge g\ge0$ at the midpoint, the entire cell has $q\ge[\max(0,g-1/1024)]^2$, since $|F'_0|\le1/2$. Multiply by $10^9$ and round **down**. A binary range-minimum tree on this integer table then gives conservative lower bounds on any contiguous group of closed cells.

Use the $m-1$ elementary gaps as coordinates. Cover their cube $[0,32]^{m-1}$ by starting with the entire cube. Each node describes closed gap intervals with endpoints on the table grid. If the sum of the lower gap endpoints is at least $a/b$, the affine span term alone suffices. Otherwise, each consecutive sum lies in the sum of its corresponding endpoint intervals. Bound $q$ from below by the minimum table entry on that interval, clipping its upper limit to 32. Clipping is valid since all points of total span $\ge32$ already satisfy the inequality; all gap coordinates are nonnegative. The lower limit is strictly below 32 because the total lower span is below $a/b<32$. Sum these lower bounds with the exact positive ownership weights and add $b$ times the lower span. If the resulting rational number is at least $a$, certify the node. Otherwise bisect its widest gap interval at its grid midpoint. Every subdivision replaces one box by two closed boxes whose union is the original. The checker asserts it never needs to split a unit grid cell; thus there is no extrapolation below the chosen precision.

The exhaustive trees had respectively 483 and 9,413 visited nodes. The triple certificate has 232 energy leaves and 10 affine-span leaves; the quartet has 4,675 energy leaves and 32 span leaves. No leaf remained unproved. Each inequality then holds globally including coincident sites, despite the intended application using separated sites. With these constants the strict high-$r$ margin follows already from $\lambda>1.31$ and $\pi>3.14$.

# Independent audit by normalized moments

A second interval proof avoids both the rational quotient for the Fourier transform and its removable pole. Write $w=2v$. For even moments of the normalized density in $w$, let
$$
 M_j=\int_0^1 w^{2j}\cos(w/\sqrt{2})\,dw
 =\sum_{k\ge0}\frac{(-1)^k}{2^k(2k)!(2j+2k+1)}.
$$
The partial sums through $k=16,17$ bound $M_j$ from above and below. Integrating the Taylor polynomial of $\cos(tw/2)$ termwise gives
$$
 F_0(t)=\sum_{j=0}^{36}\frac{(-1)^j(t/2)^{2j}}{(2j)!}\frac{M_j}{M_0}+R(t),
 \qquad |R(t)|\le\frac{(t/2)^{74}}{74!}.
$$
The remainder follows from Taylor's theorem through odd degree 73 and $|w|\le1$. For each of 4,096 equal closed cells across $[0,32]$, the checker evaluates this expression at the midpoint using rational moment intervals, rounding each term outward on a $10^{-54}$ grid. From either half of the support, the density of $|v|$ is decreasing on $[0,1/2]$, so its mean is at most that of the uniform law, $1/4$. Hence $|F_0'|\le1/4$. Subtracting $1/1024$ from the midpoint absolute lower bound and clipping at zero encloses the whole cell. These moment bounds remain valid for small $t$ without a separate formula.

The second checker forms an overlapping sparse table of cell minima, querying two dyadic intervals covering each consecutive range. It subdivides **all** gap axes together into four (triple) or eight (quartet) equal child boxes. In the two proofs it visited respectively 401 and 6,633 nodes, with 20 and 104 leaves settled by span and 281 and 5,700 leaves settled by energy. Including the root, these leaf counts match complete 4-ary and 8-ary partitions. This is independent of the first program's midpoint kernel computation, tree queries and splitting order. The exact inequality over the real simplex, not any finite sample of zeta ordinates, is what enters the translated argument.

# Scope and next test

This is a static weighted sampling estimate conditional on classical RH. It does not show convergence of the normalized double logarithm, optimality of the constants, a simple-only sampling result or an N-wave dynamical return. A natural next comparison uses all five-site windows with weights $2/(5-h)$ and checks whether the extra longer pairs outweigh the larger span cost. Allowing nonuniform allocations to the different occurrences of each pair is a different optimization. When combining two block inequalities their pair coefficients must be charged jointly; adding their separate residual improvements would count some energy twice.

Independently AI-audited research draft; no external peer review.
