import numpy as np
# Finite numerical checks of the exact packet identity, all three bounds scaled
# by an explicit loose absolute constant, and hard cut cancellation.
g=np.random.default_rng(631100)
for j in range(480):
    K=int(g.integers(2,90)); N=int(g.integers(2*K,14*K)); k=np.arange(K,N+1,dtype=float)
    t=float(10**g.uniform(-6,-1)); x=1-t; H=16*np.pi*N; u=4*np.pi*k+np.pi/2
    direct=np.sum((np.exp(1j*(H-u)*x)+np.exp(1j*(H+u)*x))/k)
    reduced=2*np.exp(1j*H*x)*np.sum(np.sin(u*t)/k)
    assert abs(direct-reduced)<2e-10 and abs(reduced)<=30*min(N*t,1,1/(K*t))
    for q in [0,K//2,K+1,(K+N)//2,N-1]:
        for sign in [-1,1]:
            v=sign*(4*np.pi*q+np.pi)
            got=((u<=v)/k).sum()-((-u<=v)/k).sum()
            # On both sides any k<=q is cut off from, or cancelled in, the imbalance.
            assert abs(got+np.sum(1/k[k>q]))<1e-12
print('480 direct positive-tone packet/endpoint estimates; 4800 two-sided harmonic hard-cut checks. No optimization claim.')

# Independent rational site indices in units of pi/2, plus exact cut masses.
from fractions import Fraction as F
from bisect import bisect_right
from itertools import accumulate
from math import gcd
ncase=0
for K,N in [(2,13),(3,43),(7,57),(11,110),(17,120),(23,125)]:
    H=32*N
    rows=sorted((H+sig*(8*k+1),F(1,k)) for sig in (-1,1) for k in range(K,N+1))
    sites=[s for s,m in rows];cum=list(accumulate((m if s%4==1 else -m for s,m in rows),initial=F(0)))
    assert all(s%8 in (1,7) and s>0 for s in sites)
    for a in range(-8*N-2,8*N+3):
        value=cum[bisect_right(sites,H+a)]
        # lower sites included iff 8k+1 >= -a; upper sites iff 8k+1 <= a.
        lower=max(K,(-a+6)//8) if a<0 else max(K,(a-1)//8+1)
        pred=-sum((F(1,k) for k in range(lower,N+1)),F(0))
        assert value==pred
        ncase+=1
# log N_j ratios exact: log N_i / log N_j = 8^(i-j).
for j in range(1,51):
    assert sum((F(1,8**l) for l in range(1,j)),F(0))==(1-F(1,8**(j-1)))/7
print(ncase,'exact two-sided hard-cut lattice sums, including endpoint ties; 50 exact log-scale geometric sums.')
