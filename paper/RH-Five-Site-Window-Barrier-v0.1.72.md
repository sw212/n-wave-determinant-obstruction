---
title: "Five-site gap charges improve the zeta sampling bound; a barrier for every finite window"
date: "1 January 2027"
geometry: margin=0.85in
---

# Statement

Assume classical RH. Use all signed, distinct ordinates of the nontrivial zeta zeros, with their full multiplicities. Erase a fixed finite nonempty set $D$ of sites. For smooth complex packets supported in $[-B,B]$, write $L_D(B)$ for the infimum of the fraction of total weighted squared Fourier sample mass left outside $D$, excluding packets of zero total mass. Use the normalization in [the four-site proof](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.71) and set $\lambda=1/2+\cot(1/\sqrt2)/\sqrt2$.

**Theorem (conditional on classical RH).** The limsup of $B^{-1}\log\log(1/L_D(B))$ is at most
$$
 \frac{2(2-0.0078)}{3-\lambda-2\pi(0.000796)}=2.389446297372029\ldots .
$$
The four-site upper bound is $2.390231400991315\ldots$; the lower bound remains 2. A separate five-configuration witness shows that this particular five-site argument, even after arbitrary reallocation of its positive pair and gap charges, cannot give an upper-bound constant smaller than $2.38910$. The witness is a limitation of the technique, **not** a new lower bound on the actual leakage slope.

# Nonuniform ownership

For five ordered sites $u_0,\ldots,u_4$ let $g_k=u_{k+1}-u_k\ge0$. Use the kernel $q(t)=|\int e^{itv} b_0(v)\,dv|^2$, where $b_0(v)=\sqrt2\cos(\sqrt2 v)/(2\sin(1/\sqrt2))$ for $|v|\le1/2$, and zero elsewhere. Let $w_{ij}\ge0$ for $0\le i<j\le4$, and $d_k\ge0$ for the four gaps. Assume a local inequality
$$
 T_w(u)+d\cdot g\ge a,\qquad T_w(u)=\sum_{i<j}w_{ij}q(u_j-u_i),\qquad
 \sum_{j-i=h} w_{ij}\le 2\quad(1\le h\le4).
$$
A given pair of sites at index distance $h$ occurs at most once in each possible internal position of a consecutive five-site window. The sum of its weights is therefore at most two, the available ordered-pair budget, without requiring equal weights at the same lag. Similarly each elementary gap occurs at most once at each window position $k$, and pays at most $\Delta=\sum_k d_k$. Applied to a maximum separated subset of size $M\ge5$ on an interval of rescaled length $LH$, the total non-close pair budget is at least $a(M-4)-\Delta LH$. The S11 close-pair count then gives the density constant $c=(3-\lambda-2\pi\Delta)/(2-a)$ and upper slope $2/c$ under the same high-translate margin (both present constants satisfy $0<c<0.85$). This derivation uses the maximum set only once; it does not add the independent gains from different choices of weights.

Use pair order $01,02,03,04,12,13,14,23,24,34$. The following two global local inequalities hold:

* Uniform: $300w=(150,200,300,600,150,200,300,150,200,150)$, all $10^6d_k=200$, $a=0.0075$. This yields $2.389842137591393\ldots$.
* Position dependent: $300w=(120,192,300,600,180,216,300,180,192,120)$, $10^6d=(155,243,243,155)$, $a=0.0078$. This yields the stated upper bound.

# From the close-pair count to the upper slope

In the angular convention $F(t)=\int f(x)e^{itx}dx$, write $N$ for the number of labels in a length-$L$ interval centred at $T$, $H=(1-\eta)\log L$ with fixed $0<\eta<1$, $V=LH/(2\pi)$ and $r=\log(e+|T|+L)/H$. Write $A_0=\int b_0^2$, $C_0=\iint|v-w|b_0(v)b_0(w)\,dv\,dw$, so $A_0+C_0=\lambda$. [The translated estimate and Jensen lemma](https://github.com/sw212/n-wave-determinant-obstruction/releases/tag/v0.1.69) give $N/V=r(1+o(1))$ and an ordered label-pair budget $\mathcal P/V\le A_0r^2+C_0+o(r^2)$ uniformly in $T$. Multiplicities enter both the diagonal and off-diagonal ordered pairs.

Fix $\beta>0$ small. The closed label graph counts self pairs and pairs at spacings $\le\beta/H$; call this ordered count $P$. The kernel on these pairs is at least $q_* = \min_{|u|\le\beta}q(u)$. A uniformly random ordering selects an independent set by keeping labels that precede all their neighbours, so the maximum independent size $M$ satisfies $M\ge\sum 1/d_v\ge(3N-P)/2$ for the integer closed degrees $d_v$, since $1/k\ge(3-k)/2$. The Cauchy bound $M\ge N^2/P$ also holds. In particular $M\gg V$ on all translates by the preceding estimates for fixed small $\beta$. Take one maximum independent set; it contains distinct sites at gaps strictly greater than $\beta/H$. Its five-site estimate applies only to non-close pairs, hence
$$
 (2q_*-a)M\ge 3q_*N-\mathcal P-\Delta LH-4a.
$$
For $1\le r\le3/2$ the limiting numerator at $q_*=1$, divided by $V$, is bounded below by the minimum of $3r-A_0r^2-C_0-2\pi\Delta$. This is attained at $r=1$ since the difference between the endpoint values is $3/2-5A_0/4>0$. For $r\ge3/2$ retain $M/V\ge(1-o(1))q_*9/(9A_0+4C_0)$ from Cauchy, with limiting lower bound greater than $0.85$. Both stated constants $c$ are strictly below $0.85$. Given $\epsilon>0$, fixing suitably small $\beta$ and then taking $L$ large gives $M/V\ge c-\epsilon$ uniformly. Deleting the fixed $D$ costs at most $|D|$ sites per tile. The separated Jensen estimate from the cited lemma now implies upper slope $2/c$: for any $\alpha>2/c$ take $2/c<\alpha_0<\alpha$ and small fixed $\epsilon,\eta,\beta$. Length-$e^{\alpha_0 B}$ tiles (with endpoint collars) then contain more than $Be^{\alpha_0 B}/\pi$ separated surviving sites. Jensen's formula at a real maximum of $F$, at radius $e^{\alpha B}$ and after subtracting the finite interpolation polynomial, gives the bound for every $\alpha>2/c$. No simplicity or variable erasure set is used.

# Certification over real four-dimensional gap space

The checker encloses $q$ from below throughout 16,384 closed cells of width $1/256$ on $[0,64]$. With $k=\sqrt2\tan(1/\sqrt2)$, its midpoint evaluation of $2[t\sin(t/2)/k-\cos(t/2)]/(t^2-2)$ uses directed integer rounding in the sine and cosine series through index 47, plus the first omitted absolute term as tail bound. After that index terms decrease for arguments at most 32. Near the removable pole, for $t\le3$, use the simple cosine lower bound on the inner half of the support from S11. Since $|F_0'|\le\int |v|b_0(v)dv\le1/4$ by monotonicity of the density of $|v|$, midpoint-to-cell loss in absolute value is at most $1/2048$. The program squares the nonnegative lower endpoint and rounds down. The sum of the gaps may exceed the table limit but then $d\cdot g\ge64\min d_k\ge a$, so it is enough to bound the part of each box with total gap at most 64.

On the cube $[0,64]^4$, lower-bound the weighted penalty at the lower corner. If that is insufficient, form the ten minorants from the minima of $q$ on the corresponding sum intervals (with upper endpoint clipped to 64) and add the weighted penalty. If still insufficient bisect the longest axis. Every split covers the original closed box. Integer comparisons prove all leaves without either skipping or extrapolating any box. The two enumerations visited 32,813 and 339,037 boxes respectively; all leaf counts are in the reference output. This is a covering proof, not sampling of real ordinates.

# Independent certificate

The second proof computes the Fourier transform without a trigonometric quotient. Use the moments $m_j=\int_0^1 w^{2j}\cos(w/\sqrt2)\,dw$ of the scaled cosine density; summing the integrated cosine series through indices 24 and 25 gives upper and lower bounds on each $m_j$. For $F_0(t)$ the coefficient of $(-1)^j(t/2)^{2j}/(2j)!$ is $m_j/m_0$. Horner evaluation through index 76 uses rational intervals rounded outwards at every step on a $10^{-62}$ grid. The omitted integral is bounded by $32^{154}/154!$ throughout $0\le t\le64$ by Taylor's theorem through degree 153. From an absolute midpoint lower bound subtract $1/2048$ for the derivative loss and truncate at zero. This also handles the removable pole without special cases. Independent upper enclosures for the finite witness use the exact rational evaluation points without the derivative loss.

A sparse table queries the minimum over two overlapping dyadic intervals covering each consecutive range of cells. Split all four coordinates simultaneously into 16 equal children each time a box is not yet certified. For uniform charges this proves 52,870 boxes by energy and 1,161 by the gap penalty, on 57,633 visited nodes. For position-dependent charges the counts are 559,842 and 1,504 on 598,769 visited nodes. No cell was left unresolved. These counts certify a cover of the continuum, not a Monte Carlo test. The independent program also encloses $A_0$ by integrating $\cos^2(w/\sqrt2)$ directly, verifies both numerical slope values, and checks the five-configuration witness below by its five probabilities. Finite checks do not replace the translated analytic estimates.

# A barrier for the whole family of such certificates

Fix $s=129/20$, $l=249/20$, and $\theta=7/10$. With probability $1-\theta$ take four gaps $(s,s,s,s)$; otherwise replace one uniformly chosen gap by $l$. The common mean of every gap is $e=s+\theta(l-s)/4=15/2$. For any pair at index distance $h$, the expected energy is the same at every position:
$$
 Q_h=(1-h\theta/4)q(hs)+(h\theta/4)q((h-1)s+l).
$$
Because $q$ and the weights are nonnegative, the four per-lag ownership bounds imply $\mathbb E T_w\le U=2\sum_{h=1}^4Q_h$. Consequently every globally valid affine certificate as above satisfies $a\le U+e\Delta$. This holds even for nonsymmetric weights and nonsymmetric penalties.

For $c_0=20000/23891$ the checker encloses the eight kernel values by rational arithmetic and obtains
$$
 U<0.00211302,\qquad c_0(2-U)>3-\lambda,\qquad c_0 e<2\pi .
$$
It follows that
$$
 3-\lambda-2\pi\Delta-c_0(2-a)
 \le 3-\lambda-c_0(2-U)+(c_0e-2\pi)\Delta<0.
$$
Thus any $a<2$ with positive derived density constant has $c<c_0$ and its resulting slope bound is greater than $2/c_0=2.38910$. This statement uses neither RH nor actual zeros for the local barrier; RH enters only the S11 sampling application. Combining the barrier and the working certificate places the infimum of the family’s upper bounds between $2.38910$ and $2.389446297372029\ldots$, without establishing attainment or sharpness. The potential further improvement within this class is less than $0.000347$. The barrier does not cover nonlinear block inequalities, six-site charges, different pair kernels, or changes in the close-pair argument.

# A barrier uniform in the window length

There is a second, weaker numerical barrier with a stronger quantifier: increasing the block length without changing the Fourier kernel or the density argument cannot make the upper bound converge to 2. For any finite $m\ge2$ use the same local setup and cap two units of ordered-pair energy per index distance. Test it on the deterministic configuration $u_j=2\pi j$. For $b_0$ on $[-1/2,1/2]$, its integral is one and its Fourier coefficients at integer frequencies are $F_0(2\pi h)$. Thus Parseval on this unit interval gives
$$
 2\sum_{h=1}^\infty q(2\pi h)=A_0-1,\qquad
 A_0=\int_{-1/2}^{1/2}b_0(v)^2\,dv
 =\frac14+\frac{1}{2k}+\frac{1}{2k^2},\qquad k=\sqrt2\tan(1/\sqrt2).
$$
The last expression follows by integrating the squared cosine, using $1/\sin^2(c/2)=1+2/k^2$ for $c=\sqrt2$. No assumption about spacings of actual zeros is being made.

Every globally valid local estimate of the specified form therefore has $a\le A_0-1+2\pi\Delta$, independently of $m$. Let $c_*=(3-\lambda)/(3-A_0)$. Since $1<A_0<1.01<\lambda<1.36$, one has $0<c_*<1$. Substitution gives
$$
 3-\lambda-2\pi\Delta-c_*(2-a)
 \le (c_*-1)2\pi\Delta\le0 .
$$
Thus the upper-bound constant furnished by **any finite window** in this affine pair-charge class is at least
$$
 2/c_*=\frac{2(3-A_0)}{3-\lambda}=2.384301309706786\ldots .
$$
This floor is on the certificates' numerical output. It does not constrain the actual slope from below. In particular, if the aim is to close the gap all the way to 2, the positive five-site improvement and any refinements that merely increase window lengths cannot do it in this fixed-kernel argument. A shorter-window ceiling and an all-window ceiling answer different questions.

# Next test

To escape the all-window barrier one must change an ingredient: for example, use a spacing restriction actually forced for the zero set but not required on all real configurations, or improve the translated pair or close-count bound. Any proposed new assumption must be proved; the test configuration alone is not evidence that zeta zeros are equally spaced. A six-site primal test could still close part of the gap above $2.38430$ but cannot reach 2 by these rules. The new local certificates and barriers have been independently AI-audited; external peer review is pending. This is a static sampling result; no N-wave flow, simplicity, or exact asymptotic is claimed.
