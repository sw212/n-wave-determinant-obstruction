---
title: "Strict improvement of the fixed-target upper slope from unavoidable triple energy"
subtitle: "A positive contribution beyond the translated close-pair count"
date: "1 January 2027"
geometry: margin=0.85in
---

# Statement

Assume the classical Riemann hypothesis. Let $\Gamma$ be the set of distinct signed real ordinates of all nontrivial zeta zeros, and let $m_t$ be the full multiplicity at $t$. Fix a finite nonempty $D\subset\Gamma$. For complex $f\in C_c^\infty(\mathbb R)$ supported in $[-B,B]$ set $F(t)=\int f(u)e^{itu}du$. Write $L_D(B)$ for the infimum of $\sum_{t\in\Gamma\setminus D}m_t|F(t)|^2/\sum_{t\in\Gamma}m_t|F(t)|^2$ over packets with positive denominator. Put

$$
 \lambda=\frac12+\frac1{\sqrt2}\cot(1/\sqrt2),\qquad \Delta=\frac{13\pi}{500000}.
$$

**Theorem (conditional on RH).** The upper bound from S09 admits the strict improvement

$$
 2\ \le\ \liminf_{B\to\infty}\frac{\log\log(1/L_D(B))}{B}
 \ \le\ \limsup_{B\to\infty}\frac{\log\log(1/L_D(B))}{B}
 \ \le\ \frac{4}{3-\lambda+\Delta}
 = 2.391511494836518\ldots .
$$

This does not prove a sharp slope. Its point is that the entire pair integral, not just its close-pair portion, contains a second constraint on the geometry of distinct sites. The previous upper bound was $2.391628291216987\ldots$.

# Three spacings cannot simultaneously have tiny pair weight

Retain S09's normalized cosine $b(v)=\sqrt2\cos(\sqrt2 v)/(2\sin(1/\sqrt2))$ on $[-1/2,1/2]$, zero outside. Define $F_0(t)=\int b(v)e^{itv}dv$ and $q(t)=F_0(t)^2$ for real $t$ (the transform here is real and even). Let

$$
 c=\sqrt2,\quad k=c\tan(c/2),\quad K=c\cot(c/2)=2/k,\quad
 d=91/5,\quad Q=13/20000.
$$

Product to sum gives

$$
 F_0(t)=K\frac{t\sin(t/2)-k\cos(t/2)}{t^2-2}.
 \tag{1}
$$

The apparent poles at $t=\pm c$ are removable; neither is a zero, since throughout $0\le t\le3$ the integral is at least $\cos(3/2)>0.07$ by positivity and normalization of $b$.

**Triple lemma.** For every $x,y\ge0$ with $x+y\le d$,

$$
 q(x)+q(y)+q(x+y)\ge Q.
 \tag{2}
$$

Here is a rationally certifiable proof, included instead of treating a numerical minimization as evidence for (2).

The constants satisfy $151/125<k<40/33$, hence $K>33/20$. One can derive these by writing $k=(\sin u/u)/\cos u$, $u=1/\sqrt2$, and using alternating Taylor bounds through the terms in $u^6$ and $u^8$. We use $3.14<\pi<3.1416$.

For $t>0$ put $\phi(t)=t/2-\arctan(k/t)$. It is strictly increasing with derivative at least $1/2$, and $\phi(c)=0$. Write $r_n$ for the unique positive solution $\phi(r_n)=n\pi$ for $n=0,1,2,\ldots$, so $r_0=c$. The numerator of (1) is $\sqrt{t^2+k^2}\sin\phi(t)$. The roots $r_n$, $n\ge1$, are the genuine positive zeros of $F_0$.

For the first two genuine roots those equations and $\arctan z<z$ give

$$
 \begin{aligned}
  2\pi<r_1<2\pi+2k/(2\pi)&<6.67,\\
  4\pi<r_2<4\pi+2k/(4\pi)&<12.77,
 \end{aligned}
$$

and if $v_n=r_n-2n\pi=2\arctan(k/r_n)$ then

$$
 v_1>2\left(\frac{1.208}{6.67}
          -\frac13\left(\frac{1.208}{6.67}\right)^3\right)>0.358,
 \qquad v_2<\frac{2(40/33)}{4(3.14)}<0.194 .
 \tag{3}
$$

Thus $2r_1-r_2=2v_1-v_2>0.522$.

Suppose (2) fails strictly, and consider each of the three arguments $t=x,y,x+y$. Then $|F_0(t)|<\sqrt Q<0.026$, so $t>3$. From (1),

$$
 |\sin\phi(t)|=\frac{t^2-2}{K\sqrt{t^2+k^2}}|F_0(t)|
          \le \frac{t}{K}|F_0(t)|<0.29 .
$$

For $0\le u\le0.29$, $\arcsin u\le1.02u$, since $\sin(1.02u)\ge1.02u-(1.02u)^3/6\ge u$. Consequently the nearest integral multiple $n\pi$ to $\phi(t)$ obeys

$$
 |t-r_n|\le \frac{2.04}{K}t|F_0(t)|
        \le \frac{2.04}{1.65}t|F_0(t)|<0.586.
 \tag{4}
$$

The inverse derivative estimate justifies the first inequality on the entire positive half-line. There cannot be a negative multiple because $\phi(t)>0$ for $t>3$. The choice $n=0$ is excluded by $r_0=c<1.415$ and $t>3$. Also $n\ge3$ is excluded by $r_n>6\pi>18.84$, whereas $t\le18.2$ and $|t-r_n|<0.586$. Thus each $t$ is close either to $r_1$ or $r_2$.

For a point close to $r_1$, the initial estimate gives $t<6.67+0.586<7.26$. Applying (4) again with $|F_0(t)|<0.026$ gives $|t-r_1|<0.234$ and $t<6.91$. For a point close to $r_2$, similarly $t<12.77+0.586<13.36$, then $|t-r_2|<0.430$ and $t<13.2$.

If both $x,y$ are near $r_2$, their sum is greater than $8\pi-0.860>d$. If just one is near $r_2$, their sum is greater than $6\pi+0.358-0.234-0.430>d$ by (3). Therefore both are near $r_1$. Their sum cannot be near $r_1$, because $x+y>4\pi-0.468>6.91$. So $x+y$ is near $r_2$. Apply (4) to the three arguments with their improved upper bounds and use Cauchy--Schwarz:

$$
 \begin{aligned}
 2r_1-r_2
 &\le |x-r_1|+|y-r_1|+|x+y-r_2|\\
 &\le \frac{2.04}{1.65}\sqrt{2(6.91)^2+(13.2)^2}
     \sqrt{q(x)+q(y)+q(x+y)}\\
 &<0.522 .
 \end{aligned}
$$

The last comparison holds by squaring and exact rational arithmetic using $Q=13/20000$. This contradicts (3), proving (2).

The argument uses the additive relation among three differences on the line. Distinct-site multiplicities do not enter the lemma.

# Independent closed-cell verification

The analytic proof of (2) uses the incompatibility of three nearby roots. A separate lower-bound certificate avoids root locations altogether. Divide $[0,d]$ into 3,640 closed intervals of width $h=1/200$. On cells ending at or below 3 use $F_0(t)\ge\cos(3/2)>0.07$. For each other cell midpoint $t$, enclose (1) with outward integer Taylor arithmetic at scale $10^{22}$; terms through index 31 are included for sine and cosine, and the next absolute term bounds the tail since the remaining term magnitudes decrease. Bound $k$ by adjacent alternating polynomials for the ratio in the first part of the proof. If $[g_-,g_+]$ encloses $F_0(t)$, then throughout that cell
$$
 |F_0|\ge\max\{0,\max(g_-,-g_+,0)-h/4\}.
$$
Indeed, the defining integral has $|F_0'|\le\int |v|b(v)dv\le1/2$. Square the bound and round down at scale $10^9$ to produce the integer cell table. For bins $i,j$ the sum lies in bins $i+j$ or $i+j+1$; at the right boundary use the final closed cell. Over the 3,316,040 admissible unordered bin pairs the smallest certified sum of the three cell bounds is $711665/10^9>13/20000$. This check covers the entire triangle rather than just its grid points. The headline theorem retains the simpler constant proved analytically. The verifier also checks 1,512 multiplicity-weighted triple ownership cases. These finite checks certify the compact-domain inequality, not the conditional asymptotic pair estimate [1].

# The translated pair budget has a positive remainder

We cite the audited S09 pair estimate [1, equations (4)--(7)], spelling out its parameters so that no additional asymptotic or regularity assumption is hidden. Let $J$ be an arbitrary interval of length $L$ centred at $T$, fix $0<\eta<1$, put $H=(1-\eta)\log L$, $W=\log(e+|T|+L)$ and $r=W/H\ge1$. With $a=b*\widetilde b$, $A=a(0)$ and $C=\int |s|a(s)\,ds$ ($A+C=\lambda$), the ordered label sum including full multiplicity satisfies uniformly in $T$,

$$
 {\cal P}:=\sum_{t,u\in J}m_tm_u q(H(t-u))
 \le \frac{LH}{2\pi}\left[Ar^2+C+o(r^2)\right].
 \tag{5}
$$

The weighted label count is $N=(1+o(1))LW/(2\pi)$. Here $m_t$ is the full multiplicity of the distinct site $t$; all sums are finite. The test $q=F_0^2$ is nonnegative.

Fix a sufficiently small constant $\beta>0$ as in S09. Its preliminary separation theorem (8a) guarantees an independent set of at least $(c_*-\varepsilon)LH/(2\pi)$ distinct surviving sites in $J$, where $c_*=(3-\lambda)/2$. For all sufficiently small $\beta$ and large $L$, uniformly in $T$, we may assume the selected count $M$ satisfies

$$
 M\ge\frac{13}{100}LH.
$$

Indeed $c_*>0.82$ by S09's enclosures and $2\pi(13/100)<0.82$, with a strict margin. This preliminary set is used only to establish an energy correction, not as the eventual stronger separation set. Write the selected sites in increasing order as $s_1,\ldots,s_M$, each with one chosen label and with separation greater than $\beta/H$.

For $i=1,\ldots,M-2$ take the consecutive triples $(s_i,s_{i+1},s_{i+2})$. Their scaled spans satisfy

$$
 \sum_{i=1}^{M-2}H(s_{i+2}-s_i)
 =H(s_M+s_{M-1}-s_1-s_2)\le 2LH.
$$

There are at least $M-2-2LH/d$ triples of scaled span at most $d$. Since $13/100-10/91>1/50$, this count is at least $LH/50$ for sufficiently large $L$. Each such triple contributes the sum of its three pair weights, at least $Q$ by (2). Every unordered pair of selected labels occurs in at most two of the triples; counting ordered label pairs therefore gives at least $QLH/50$ total pair weight from these triples. No selected pair is a close label pair, because the sites were selected with separation greater than $\beta/H$.

Let $P_J$ be the number of ordered close label pairs, including each self pair, with distance at most $\beta/H$. Put $q_*=\min_{|u|\le\beta}q(u)$. Nonnegativity and the disjointness from the close pairs give

$$
 P_J q_*+\frac{Q}{50}LH\le{\cal P}.
$$

With $\Delta=2\pi Q/50=13\pi/500000$, (5) now supplies

$$
 P_J q_*\le\frac{LH}{2\pi}
          \left[Ar^2+C-\Delta+o(r^2)\right].
 \tag{6}
$$

This is the improvement: the pair budget used by S09 was not entirely available to the close pairs.

# Separation and Jensen with the improved constant

As in S09, use the graph on the $N$ labels, joining labels whose sites are at distance at most $\beta/H$. Its closed degrees sum to $P_J$, and the Caro--Wei random-order bound gives an independent set of size at least

$$
 \max\left(\frac{N^2}{P_J},\frac{3N-P_J}{2}\right).
$$

On the compact range $1\le r\le3/2$, divide the second bound by $LH/(2\pi)$ and use (6):

$$
 \frac{\#\{\text{separated labels}\}}{LH/(2\pi)}
 \ge \tfrac12\left(3r-\frac{Ar^2+C-\Delta}{q_*}\right)-o(1).
$$

At $q_*=1$ this concave quadratic is minimized over $[1,3/2]$ at $r=1$, by the same strict endpoint comparison as in S09 (adding $\Delta/2$ to both values). The minimum is $c_\Delta=(3-\lambda+\Delta)/2$. For $r\ge3/2$ use S09's first bound, which yields limiting normalized count at least $9/(9A+4C)>0.85$ as $q_*\to1$. S09's enclosures give $c_\Delta<0.8451$, since $\lambda>1.31$ and $\Delta<0.0001$. Thus there is a uniform strict margin also on the high-$r$ range. Taking $\beta$ sufficiently small, then $L$ sufficiently large, and discarding the fixed finite $D$ if necessary, every translate contains at least

$$
 (c_\Delta-\varepsilon)\frac{LH}{2\pi}
$$

distinct surviving sites separated by more than $\beta/H$, for any fixed $\varepsilon>0$.

Now apply S09's Jensen and polynomial subtraction argument with this new density constant. Explicitly, take $\alpha>2/c_\Delta$, choose $2/c_\Delta<\alpha_0<\alpha$, then choose the fixed margins sufficiently small that $(c_\Delta-\varepsilon)(1-\eta)\alpha_0/2>1$. Intervals of length $L=e^{\alpha_0 B}$ (after fixed endpoint collars) contain strictly more than $BL/\pi$ uniformly separated distinct survivors. Tile to both sides of a real maximum of the Fourier packet, out to radius $R=e^{\alpha B}$. The separated interpolation costs $\exp(O(BR))$ and Jensen's bound is $2BR/\pi+O(1)$; the selected zero sum has a strictly larger leading coefficient. The contradiction gives $L_D(B)\ge[1+O_D(1)\exp(O(B e^{\alpha B}))]^{-1}$. These steps of S09 require only the uniform translated separated-density estimate just improved. Letting $\alpha\downarrow2/c_\Delta$ proves the claimed upper slope, with the old lower slope unchanged.

# Scope and follow-on

The method gives a small certified strict improvement rather than a qualitative change in the open problem. S09's minimality of $\lambda$ among autocorrelation generators and the singleton/dimer equality example concern only a two-count relaxation. The positive triple contribution identifies one additional constraint beyond that relaxation.

A possible substantial next step is to bound positive nonlocal energy of blocks of more than three mutually selected sites at their forced density, jointly with close multiplicity labels. A numerical optimizer alone cannot certify that improvement. No equality, simple-only sampling, unconditioned projected-ordinate theorem, or N-wave dynamical claim is made.

# Source

1. [S09: Explicit upper double-logarithmic slope, immutable v0.1.69](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.69), translated pair estimate and separated Jensen converse. The earlier lower slope is established in [S08, v0.1.68](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.68).

Independently AI-audited research draft. No external peer review.
