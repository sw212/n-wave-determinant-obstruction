---
title: "A sharp global bound for folded overlap"
subtitle: "D31-S17 | Joint use of two lattice tests"
date: "1 January 2027"
geometry: margin=0.85in
---

# The global bound and its positive remainder

Let $b\ge0$ be a probability density in $L^2(\mathbb R)$ supported in an interval of length one. Put $t=\pi^2/72,\ d=6t=\pi^2/12$, and define
$$
 A=\int b^2,\quad C=\mathbb E |X-Y|,\quad E=C-t(3-A),\quad R=\int b(x)b(x+d)\,dx,
$$
where $X,Y$ are independent with density $b$. There is **no small-deficit assumption**. With $\widehat b(\xi)=\int e^{i\xi x}b(x)\,dx$, one has the exact identity
$$
 E-2tR=2\,\mathbb E[(|X-Y|-d)_+]
 +\frac{2t}{d}\sum_{n=3,5,7,\ldots}(1-n^{-2})\,|\widehat b(n\pi/d)|^2.
$$
Both terms are nonnegative. It follows that $R\le E/(2t)$ on the whole class, with best constant and strict inequality at each positive deficit. In the affine-window certificate class of [S14](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.74), jointly using the two lattice tests then yields the method-output barrier
$$
 2/c\ \ge\ 2/[1-t-(1-d)/12]=2.35813532403369\ldots .
$$
This is not a lower bound for the actual zeta slope. Its [RH-conditional interval](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.72) stays unchanged.

## Fourier proof

Let $T(r)=|r|$ on $[-d,d]$, extended with period $2d$. Since $|X-Y|\le1<2d$,
$$
 T(X-Y)=|X-Y|-2(|X-Y|-d)_+ .
$$
Integrating twice by parts on the two linear pieces (or integrating the cosine coefficient directly) gives the everywhere absolutely convergent triangle-wave series
$$
 T(r)=d/2-(4d/\pi^2)\sum_{n=1,3,\dots}\cos(n\pi r/d)/n^2.
$$
Independence turns the expectation of the cosine into $|\widehat b(n\pi/d)|^2$. For any length-$d$ interval $I$ define the signed fold $v(x)=\sum_{j\in\mathbb Z}(-1)^j b(x+jd)$. It is antiperiodic under a shift by $d$. The odd modes $\exp(i n\pi x/d)$, $n$ odd of both signs, are a complete orthogonal basis on $I$: multiply the ordinary period-$d$ basis by $\exp(i\pi x/d)$. Their coefficient moduli for $v$ are $|\widehat b(n\pi/d)|/d$, by unfolding. Squaring the signed fold and integrating gives $A-2R$, since shifts by $2d$ have no overlap. Parseval therefore gives
$$
 t(A-2R)=(2t/d)\sum_{n=1,3,\dots}|\widehat b(n\pi/d)|^2.
$$
Add the expected triangle-wave series and subtract $3t$. Now $d/2=3t$ and $4d/\pi^2=2t/d$. Both the constant and the first odd harmonic cancel exactly. No sign choice, support recentering or moment approximation enters this derivation.

## Equivalent real-space identity and sharpness

Translate the mean to zero. Put $a=d/2$; let $b_0=(\pi/(2d))\cos(\pi x/d)$ on $[-a,a]$, zero elsewhere. With $G(x)=\int_{-\infty}^x(b-b_0)$, let $P(x)=\sum_j(-1)^jG(x+jd)$ there. It is an $H^1$ antiperiodic primitive. The signed fold of $b_0$ has only the fundamental pair of modes. Hence Parseval applied to $P$ and $P'$, with $t(\pi/d)^2=2$, identifies the spectral sum in the theorem with
$$
 t\int_{-a}^a|P'|^2-2\int_{-a}^a|P|^2.
$$
This is precisely the antiperiodic Wirtinger gap, not an estimate obtained by discarding a signed term. If the spread term vanishes, the essential support diameter of $b$ is at most $d$ (use intervals of positive mass near its essential endpoints). Then $R=0$ since shifted supports intersect at most at an endpoint up to null sets. Equality in the bound therefore forces $E=0$, which by [S15](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.75) characterizes translates of $b_0$. Conversely $b_0$ gives equality. The edge perturbations from [S16](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.76) give positive deficits tending to zero with $R/E\to1/(2t)$: put equal height-one slivers of width $2s$ at both support endpoints of $b_0$ and remove their total mass with an even central smooth bump. In the recentered deficit identity this gives $E=4ts+O(s^2)$, $R=2s+O(s^2)$. Thus no smaller global constant works.

## What the two lattice tests actually bound

We use the same normalized S14 generator as above, with $A+C<3$. A certificate has nonnegative pair weights of total at most two at each positive index lag, nonnegative adjacent-gap charges of total $\Gamma$, and an affine lower bound $a'<2$ valid for all ordered real sites, with pair kernel $q(u)=|\widehat b(u)|^2$. It returns $2/c$ where $c=(3-A-C-2\pi\Gamma)/(2-a')>0$. For a lattice of spacing $2\pi/r$ the pair sum is at most $2\sum_{h\ge1}q(2\pi h/r)=J_r-1$ by ordinary periodization and Parseval, where $J_r=r\int_0^r|\sum_j b(x+jr)|^2dx$. The charged gaps contribute exactly $2\pi\Gamma/r$, so
$$
 a'\le J_r-1+2\pi\Gamma/r.
$$
At $r=1$, $J_1=A$. At $r=d$, only adjacent copies can overlap and $J_d=d(A+2R)\le d(A+E/t)$. The input charges have not been retuned between the tests. Define
$$
 e=E/(3-A),\quad U=1-t-e,\quad z=2\pi\Gamma/(3-A),\quad p=(3-J_d)/(3-A).
$$
Here $A\ge1$ by the unit support and $3-A>0$; positivity of the original numerator implies $0\le z<U<1$. The two tests and the overlap bound give
$$
 c\le U-(1-c)z,\qquad cp\le U+(c/d-1)z,\qquad
 p\ge1+(1-d)/2-6e .
$$
Indeed $p-1\ge(1-d)A/(3-A)-(d/t)e$. The first test implies $c\le(U-z)/(1-z)\le U$.

For comparison, if one simply cuts at $e_0=[d(1+(1-d)/2)-1+t]/(6d-1)$, then $e\ge e_0$ gives $c\le1-t-e_0$. For $e\le e_0$, $p>0$ and $U/p\le (1-t-e)/(1+(1-d)/2-6e)\le d$, the last fraction increasing to $d$. Subtracting $(U/p)(2-a')$ from the numerator of $c$ and using the second lattice gives a nonpositive residual since $U/p\le d$, so $c\le U/p\le d$. This yields only $2/c\ge2.340141368232318\ldots$.

## Keeping the common charge improves the barrier

Let $a_0=(1-d)/2,\ q_0=1/d-1$. If $c>d$, the first test bounds $z\le(U-c)/(1-c)$, and its coefficient in the second test is now positive. Substitution and cancellation of $c>0$ give
$$
 (1-c)(p-1)\le q_0(U-c).
$$
Using $p-1\ge a_0-6e$ yields
$$
 a_0(1-c)-q_0(1-t-c)\le[6(1-c)-q_0]e
 \le[6(1-c)-q_0](1-t-c)
$$
because $c\le U\le1-t$ and $6t>q_0$. Cancel the matching $q_0$ terms and divide by $1-c>0$. This proves $c\le1-t-a_0/6$. The same conclusion holds when $c\le d$, since $d<1-t-a_0/6$. No optimality claim about the full method class is implied. The squared projection density constraints and the spread term have not been fully used.

## Verification and scope

The first checker integrates the real-space remainder on 18 asymmetric and disconnected histograms and encloses the preliminary cutoff using rational Machin bounds. The independent checker uses nonuniform histograms, direct exact cell integrals for each pair distance, a finite odd-frequency sum and an analytic bounded-variation tail estimate to check the spectral formula; it separately verifies the common-charge elimination and final decimal interval. Neither checker assumes RH. This improves the [published local result](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.76) and the [earlier global method barrier](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.75). It does not improve the actual RH slope bounds $2$ and $2.389446297372029\ldots$.

AI-assisted research draft. External peer review pending.
