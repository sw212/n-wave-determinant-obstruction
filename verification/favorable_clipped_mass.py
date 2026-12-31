"""Finite diagnostics for proof plumbing only, not a fitted spectrum."""
from fractions import Fraction as Q
from itertools import combinations
from math import sqrt,log,pi
import numpy as np
rng=np.random.default_rng(310126)
n=0
# Exact exhaustive deletion minimization to check the clipping coefficient.
for m in range(1,10):
 for j in range(31):
  xs=[Q(int(z),37) for z in rng.integers(1,75,size=m)]
  t=Q(2,1+int(rng.integers(1,16)))
  a=min(sum(xs[i] for i in range(m) if i not in J)+t*len(J) for k in range(m+1) for J in combinations(range(m),k))
  assert a==sum(min(z,t) for z in xs)
  n+=1
print(n,'exact adversarial-erasure minima agree with atomwise clipping.')
# Finite orthonormal sinc translates span subspaces of PW_1/2 with a kernel
# explicitly computed for arbitrary occupied/deleted test points.
n=0
for K in (5,13,31,61):
 for k in (0,1,3,K//2,K-1):
  grid=np.arange(K)*2*pi;erase=rng.random(k)*K*2*pi
  def basis(x):return np.sinc((x[:,None]-grid[None,:])/(2*pi))/sqrt(2*pi)
  E=basis(erase);V=np.linalg.svd(E,full_matrices=True)[2][k:].T if k else np.eye(K)
  ev=basis(np.r_[grid,erase,np.linspace(-17,K*2*pi+17,137)])@V
  assert np.max(np.sum(abs(ev)**2,axis=1))<=1/(2*pi)+8e-15
  assert (not k) or np.max(abs(E@V))<1e-14
  n+=len(ev)
print(n,'bandlimited kernel evaluation bounds, including deleted frequencies and exact sinc centers.')
# Aggregate per-tile analytic errors, comparing with the integrals themselves.
n=0
for X in (10003,46123,183911,567201,1019883):
 D=sqrt(X)
 for frac in (0,.0002,.01,.127,.411,.962,1):
  end=X+frac*X;N=int((end-X)//D);lost=log(end/X)-sum(D/(X+(i+1)*D) for i in range(N))
  assert -2e-13<=lost<= 2*D/X+2e-13
  n+=1
print(n,'partial-shell right-endpoint and discarded-length bounds.')

# Independent audit: test the sign with genuinely projected real cone vectors.
from itertools import combinations as choose
t=(np.arange(257)+.5)/257
m=0
for trial in range(14):
    tones=np.sort(rng.uniform(-13,32,4))
    mat=np.exp(1j*t[:,None]*tones)
    A=np.r_[mat.real,mat.imag];target=np.r_[t*0,1+0*t]
    # Exact active-set enumeration in the discretized Hilbert space.
    best=(np.inf,None)
    for r in range(5):
        for ix in choose(range(4),r):
            ix=list(ix);a=np.zeros(4)
            if r:a[ix]=np.linalg.lstsq(A[:,ix],target,rcond=None)[0]
            if a.min()>=-2e-14 and np.linalg.norm(A@a-target)<best[0]:best=(np.linalg.norm(A@a-target),a)
    g=A@best[1];pol=A.T@(target-g)
    assert pol.max()<7e-12 and abs((target-g)@g)<7e-12
    for n in range(19):
        v=A@rng.uniform(0,2,4)
        assert g@v>=target@v-1e-11
        m+=1
print(m,"independent nonnegative-mixture polarity comparisons (four-tone finite cones).")
# For w(y)=sinc((y-u)/2)^2/(2 pi), U(t)=(1-|t|)_+ exp(iut).
# Re inner product against e_s is (1-cos(s-u))/(s-u)^2, exactly pi*w(s).
from math import sin
for delta in np.r_[np.linspace(-57,57,313),1e-9,0]:
    lhs=.5 if delta==0 else 2*(sin(delta/2)/delta)**2
    assert abs(lhs-np.sinc(delta/(2*pi))**2/2)<4e-16
print(315,"exact Fourier-pair normalization identities, including the zero difference.")
