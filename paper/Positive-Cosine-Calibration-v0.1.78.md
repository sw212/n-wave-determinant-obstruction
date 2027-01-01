---
title: "A positive cosine calibration for the two-lattice barrier"
subtitle: "D31-S18 | Affine-window certificates"
date: "1 January 2027"
geometry: margin=0.85in
---

# Statement

Every admissible nonnegative affine-window certificate of [S14](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.74) returns a number $2/c$ satisfying
$$
 2/c\ \ge\ 2/(1-r-3/819200)>2.36113520422452.
$$
The constant $r$ is given explicitly below. This improves the [S17 method floor](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.77), $2.35813532403369\ldots$. It is a necessary condition on numerical outputs of one proof method. It does **not** raise the lower bound $2$ on the actual arithmetic slope, lower the RH-conditional upper bound $2.389446297372029\ldots$, or show that the method floor is attainable.

Translate the support of the nonnegative unit-mass $L^2$ generator $b$ into $[0,1]$, extending it by zero. Write $A=\int b^2$, $C=\iint |x-y|b(x)b(y)\,dx\,dy$, $q(u)=|\int e^{iux}b(x)\,dx|^2$. The certificate assumes $A+C<3$ and an affine inequality
$$
 \sum_{i<j} w_{ij}q(u_j-u_i)+\sum_i g_i(u_{i+1}-u_i)\ \ge\ a'
$$
for all ordered real sites of its specified finite length. Here $w_{ij},g_i\ge0$, $\sum_{j-i=h}w_{ij}\le2$ for every positive lag $h$, $\Gamma=\sum_i g_i$, $a'<2$, and $c=(3-A-C-2\pi\Gamma)/(2-a')>0$. Nothing below recalibrates $\Gamma$ when the sites are changed.

# Retain the energy in both lattice tests

Set $t=\pi^2/72$, $d=6t$, $a=(1-d)/6$, $F=3-A$, $R=\int b(x)b(x+d)\,dx$, $E=C-tF$, $D=E-2tR$. We shall use $D\ge2S(b)$, where $S(b)=\iint (|x-y|-d)_+ b(x)b(y)\,dx\,dy$. In fact [S17](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.77) gives the identity
$$
 D=2S(b)+(2t/d)\sum_{n=3,5,\ldots}(1-n^{-2})q(n\pi/d).
$$
For a direct verification, periodically extend $|x|$ from $[-d,d]$ with period $2d$; its constant term is $d/2$ and odd cosine coefficients are $-4d/(\pi^2 n^2)$. On differences of points in $[0,1]$ this triangle wave is $|x-y|-2(|x-y|-d)_+$. The signed periodization $\sum_j(-1)^j b(x+jd)$ has squared integral $A-2R$ on $[0,d]$ (since $2d>1$). The odd-frequency Parseval identity turns $t(A-2R)$ into $(2t/d)\sum_{n=1,3,\ldots}q(n\pi/d)$. Adding the two series cancels the first harmonic and constant as claimed.

At ordered sites $u_j=2\pi j/s$, the gap term is $2\pi\Gamma/s$. The pair term is at most $2\sum_{h\ge1} q(2\pi h/s)=J_s-1$, with $J_s=s\int_0^s|\sum_j b(x+js)|^2\,dx$ by ordinary Parseval. Thus $a'\le J_s-1+2\pi\Gamma/s$ for the **same** certificate at both $s=1,d$. We have $J_1=A,\ J_d=d(A+2R)$. Write $e=E/F$, $U=1-t-e=1-C/F$, $z=2\pi\Gamma/F$, $p=(3-J_d)/F$. Since $1\le A<3$, $F>0$; also $0\le z<U<1$ by the positive numerator and $C>0$. Multiplying the two lattice inequalities by $c$ and using its defining formula gives
$$
 c\le U-(1-c)z,\qquad cp\le U+(c/d-1)z.
$$
The first implies $c\le(U-z)/(1-z)\le U\le1-t$. In the case $c>d$, insert its upper bound on $z$ in the second, whose coefficient of $z$ is positive. Division by $c>0$ gives $(1-c)(p-1)\le v(U-c)$, with $v=1/d-1$. Now
$$
 p-1=\{(1-d)A+6D\}/F-6e .
$$
Let $y=1-t-c$. We have $e\le y$ and $6(1-c)\ge6t=d>v$. Substitution gives
$$
 (1-c)\{(1-d)A+6D\}/F
 \le vy+[6(1-c)-v]e \le 6(1-c)y .
$$
The sign matters here: the upper bound on $e$ cannot be substituted into a negative coefficient. Combining this inequality with $c\le1-C/F$ proves
$$
 F(1-c)\ge \max\{C,\ 3t+(a-t)A+D\}. \tag{1}
$$
This argument does not divide by $p$ or assume the folded test has positive intercept. The case $c\le d$ will be included by direct comparison at the end.

# A calibration valid for every generator

Take $k=113/50$, $\rho=2/k^2$, and on $[0,1]$ let
$$
 b_*(x)=\frac{k\cos(k(x-1/2))}{2\sin(k/2)},\qquad
 A_*=\frac{k^2(1+\sin(k)/k)}{8\sin^2(k/2)},\qquad
 B=\tfrac12+\cot(k/2)/k .
$$
This is a positive normalized density with squared norm $A_*$. The potential $\rho b_*(x)+\int |x-y|b_*(y)\,dy$ has zero second derivative on the interval and is symmetric about $1/2$, so is constant; its value at $x=0$ is $B$. Integrating against $b_*$ gives $C(b_*)+\rho A_*=B$.

For $h=b-b_*$ set $H(x)=\int_0^x h$; $H(0)=H(1)=0$. Integration by parts gives $\iint |x-y|h(x)h(y)\,dx\,dy=-2\int H^2$: indeed the first derivative of the convolution with $|x|$ is $2H$ on $[0,1]$. The linear variation is $2B\int h=0$. Dirichlet Wirtinger therefore implies, writing $X=\|h\|_2$,
$$
 C+\rho A=B+\rho\int h^2-2\int H^2\ \ge B+\gamma X^2,\qquad \gamma=\rho-2/\pi^2>0 .
$$
No symmetry, endpoint regularity, or closeness assumption is made on $b$.

Set $\theta=a/(\rho-B/3+a)$ and $r=t+\theta(B/3-t)$. The rational checks below give $0<\theta<0.17$. Take weights $\theta,1-\theta$ on the two lower bounds in (1). The constant and $A$ coefficients become $3r$ and $-r$ because $\theta(\rho-B/3)=(1-\theta)a$. Thus
$$
 F(1-c-r)\ge\theta\gamma X^2+(1-\theta)D. \tag{2}
$$

# Why the surplus cannot vanish

Let $L=1-d$, $K(x,y)=(|x-y|-d)_+$ on $[0,1]^2$. Integrating over the two edge triangles gives $\iint K=L^3/3$, $\iint K^2=L^4/6$. The Hilbert--Schmidt bound, applied to the two cross terms and the quadratic difference, gives
$$
 |S(b)-S(b_*)|\le L^2 X(2\sqrt{A_*}+X)/\sqrt6 .
$$
Since $b_*(x)\ge b_*(0)>1/2$, $S(b_*)\ge L^3/12$. If $X\ge1/64$, the right side of (2) is at least $\theta\gamma/4096>0.03/4096$. If $X\le1/64$, use $2\sqrt{A_*}<41/20$, $\sqrt6>61/25$ to obtain
$$
 S(b)\ge L^3/12-\frac{L^2(41/20+1/64)}{64(61/25)}
 >0.0000493821659 .
$$
Then $(1-\theta)D\ge2(1-\theta)S(b)>0.03/4096$. As $F=3-A\le2$, both branches in (2) imply $1-c\ge r+3/819200$. The same bound holds for $c\le d$ because $d<1-r-3/819200$.

# Numerical certificate and limits

The companion checker uses alternating rational Taylor bounds for the sine and cosine and for the arctangents in Machin's identity for $\pi$. Its interval bounds give $\theta\gamma>0.03023138584$, $b_*(0)>0.53308$, and
$$
  2.36113520422452<2/(1-r-3/819200)<2.36113520422455.
$$
The two decimal endpoints enclose the **explicit floor**, not every certificate output. The independent replay checks the algebraic elimination directly on rational, disconnected densities and feasible shared-charge examples, and calibrates the potential and the energy identity by a separate calculation. These discrete tests illustrate, but do not replace, the global proof.

What remains unknown is the optimum of the full two-lattice certificate class, let alone the actual arithmetic slope. See [S12](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.72) for the latter bounds. This note uses neither a conjecture about zeta zeros nor an arithmetic realization of arbitrary generators. AI-assisted research draft; external peer review pending.
