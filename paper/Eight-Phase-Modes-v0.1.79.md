---
title: "Eight phase modes in the affine-window method bound"
subtitle: "D31-S19 | A centered Gram certificate"
date: "1 January 2027"
geometry: margin=0.85in
---

# Statement and scope

Every admissible nonnegative affine-window certificate of [S14](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.74) returns a number $2/c$ with
$$
 \frac2c\ \ge\ M_{19}:=\frac{2}{1-r-T(u)/2},
 \qquad 2.3623111147<M_{19}<2.3623111148 .
$$
Here $r$ and the rational eight-vector $u$ are specified below. This improves the [S18](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.78) method floor $2.361135204224535\ldots$. The interval encloses our explicit constant, not the output of every certificate. The arithmetic lower and RH-conditional upper bounds on the actual slope remain $2$ and $2.389446297372029\ldots$, respectively ([S12](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.72)). We do not assert that any certificate attains $M_{19}$.

The generator $b\ge0$ is real, lies in $L^2$, and has mass one and support inside an interval of length one. Translate this interval to $[0,1]$; $q(s)=|\int b(x)e^{isx}\,dx|^2$ is unchanged. Set $A=\int b^2,\ C=\iint |x-y|b(x)b(y)\,dx\,dy$, $A+C<3$. The affine certificate requires
$$
 \sum_{i<j} w_{ij} q(s_j-s_i)+\sum_i g_i(s_{i+1}-s_i)\ \ge a'
$$
for every ordered configuration of the specified finite length, with $w_{ij},g_i\ge0$, $\sum_{j-i=h} w_{ij}\le2$ for every $h\ge1$, $\Gamma=\sum_i g_i$, $a'<2$, and $c=(3-A-C-2\pi\Gamma)/(2-a')>0$. There is one common set of charges in both lattice tests. Normalization gives $1\le A<3$, hence $0<F:=3-A\le2$.

# Two lattice inequalities and the available energy

Write $t=\pi^2/72,\ d=6t,\ a=(1-d)/6,\ R=\int b(x)b(x+d)\,dx$. Define $D=C-tF-2tR$ and $S=\iint (|x-y|-d)_+ b(x)b(y)\,dx\,dy$. The [S17](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.77) identity is
$$
 D=2S+\tfrac{2t}{d}\sum_{j=3,5,\ldots}(1-j^{-2})q(j\pi/d)\ \ge0.
$$
Indeed, the triangle wave of period $2d$ agrees with $|z|-2(|z|-d)_+$ for $|z|\le1$. Its odd cosine coefficients are $-4d/(\pi^2j^2)$. The antiperiodic sum of the translates of $b$ by $d$ has squared integral $A-2R$ on $[0,d]$. Parseval and $d/2=3t,\ 4d/\pi^2=2t/d$ give this identity, including cancellation of the $j=1$ coefficient.

For clarity, the lattice elimination can be done without assuming an upper bound on the number of sites. Test the affine inequality at $s_i=2\pi i/\ell$, $\ell=1,d$. The pair sums are bounded by $2\sum_{h\ge1}q(2\pi h/\ell)=J_\ell-1$ with $J_1=A,\ J_d=d(A+2R)$ by ordinary Parseval. Thus $a'\le J_\ell-1+2\pi\Gamma/\ell$. Set $U=1-C/F,\ z=2\pi\Gamma/F,\ p=(3-J_d)/F$; positivity gives $0\le z<U<1$. Substitution gives $c\le U-(1-c)z$ and $cp\le U+(c/d-1)z$. The first implies $c\le U$, hence $c\le1-t$ since $C-tF=D+2tR\ge0$. If $c>d$, eliminate $z$ with its upper bound $(U-c)/(1-c)$ to get
$$
 (1-c)(p-1)\le (1/d-1)(U-c).
$$
Write $v_0=1/d-1,\ e=C/F-t,\ y=1-t-c$. Then $e\le y$ and $p-1=((1-d)A+6D)/F-6e$. Since $6(1-c)\ge d>v_0$, the preceding display implies $(1-c)((1-d)A+6D)/F\le v_0 y+(6(1-c)-v_0)e\le6(1-c)y$. Together with $c\le U$, this yields
$$
 F(1-c)\ \ge\ \max\{C,\ 3t+(a-t)A+D\}. \tag{1}
$$

Take $k=113/50,\ \rho=2/k^2$, $b_*(x)=k\cos(k(x-1/2))/(2\sin(k/2))$ and $B=\tfrac12+\cot(k/2)/k$. The density $b_*$ has unit mass and is positive. Its potential $\rho b_*+\int |x-y|b_*(y)\,dy$ is constant $B$: the second derivative vanishes, symmetry removes the linear term, and evaluation at $0$ gives $B$. For $h=b-b_*$ and $H(x)=\int_0^x h$, both endpoint traces of $H$ vanish. The vanishing first variation and integration by parts give the exact identity
$$
 C+\rho A=B+\rho\|h\|_2^2-2\|H\|_2^2.
$$
Set $\theta=a/(\rho-B/3+a)$ and $r=t+\theta(B/3-t)$. The checker verifies $0<\theta<1$. Apply (1) with weights $\theta,1-\theta$: $\theta(\rho-B/3)=(1-\theta)a$ cancels the affine energy coefficient and leaves
$$
 F(1-c-r)\ge\theta(\rho\|h\|_2^2-2\|H\|_2^2)+(1-\theta)D. \tag{2}
$$

# Midpoint parity and an eight-dimensional dual certificate

Expand the real, mean-zero $h$ in the orthonormal basis $\sqrt2\cos(n\pi x)$, $n\ge1$. The primitive operator is continuous $L^2\to L^2$ and takes those cosines to the orthogonal sines divided by $n\pi$. Thus the eigenvalues of the quadratic form in (2), before scaling by $\theta$, are $\rho-2/(n\pi)^2>0$. The midpoint-even part $v(x)=(h(x)+h(1-x))/2$ uses only even $n\ge2$ and has mean zero. The discarded midpoint-odd part can only increase the Hessian. Hence the scaled Hessian is at least $g\|v\|_2^2$ for $g=\theta(\rho-1/(2\pi^2))>0$. No symmetry of $b$ was required.

For odd $j\ge3$ put $\lambda_j=j\pi/d,\ \phi_j(x)=\cos(\lambda_j(x-1/2)),\ f_j=\phi_j-\int\phi_j,\ m_j=\int b_*\phi_j$, and $\alpha_j=(1-\theta)(2t/d)(1-j^{-2})$. The word “odd” here indexes the lattice harmonics: their **centered cosines are even** about the midpoint. The real part after phase centering is $\int b\phi_j=m_j+\langle v,f_j\rangle$. Therefore $q(\lambda_j)\ge(m_j+\langle v,f_j\rangle)^2$, even for nonsymmetric input. Discard $2S$, the imaginary parts and the unused modes in (2). Given any finite selected index set and real vector $u$, complete squares twice:
$$
 \begin{split}
 F(1-c-r)&\ge g\|v\|^2+\sum_j\alpha_j(m_j+\langle v,f_j\rangle)^2\\
 &\ge 2u^\top m-\sum_j u_j^2/\alpha_j-\|\textstyle\sum_j u_j f_j\|^2/g=:T(u).
 \end{split}
$$
Specifically, the discarded nonnegative terms are $\sum_j\alpha_j(m_j+\langle v,f_j\rangle-u_j/\alpha_j)^2$ and $g\|v+\sum_j u_jf_j/g\|^2$. No division by a Gram determinant is needed. With $G_{ij}=\langle f_i,f_j\rangle$, the optimum of this finite *relaxation* over $u$ is $m^\top(\operatorname{diag}(\alpha_j^{-1})+G/g)^{-1}m$; the matrix is positive definite because the diagonal is positive and $G$ is a Gram matrix.

Let $s(z)=2\sin(z/2)/z,\ s(0)=1$. Integration on the centered unit interval gives
$$
 m_j=\frac{k}{4\sin(k/2)}[s(\lambda_j-k)+s(\lambda_j+k)],\quad
 G_{ij}=\frac{s(\lambda_i-\lambda_j)+s(\lambda_i+\lambda_j)}{2}-s(\lambda_i)s(\lambda_j).
$$
Use $j=3,5,7,9,11,13,15,17$ and $10^6 u=(-7532,626,2143,-2676,1868,-499,-753,1433)$. Directed rational intervals give $0.00085061300222<T(u)<0.00085061300223$. Since $F\le2$ and $T(u)>0$, (2) gives $c\le1-r-T(u)/2$ when $c>d$. The checker also verifies $d<1-r-T(u)/2$; this covers the other branch. The denominator is positive, as required for the theorem.

# Verification and remaining question

The primary checker bounds $\pi$ via Machin's identity, reduces trigonometric arguments modulo $2\pi$, and encloses the finite Taylor sums with remainder and argument uncertainty. It uses exact rationals with outward rounding. The independent replay instead integrates the eight centered probes and their Gram products by quadrature, checks arbitrary nonsymmetric perturbations against the exact parity energy and dual square identities, and solves the relaxed primal and dual problems separately. Only the rational interval certificate is needed for the decimal theorem. Neither the finite relaxation nor the remaining gap to the RH upper bound determines the optimum of the full affine-window method. AI-assisted research draft; external peer review pending.

