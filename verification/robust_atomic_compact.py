"""Synthetic finite checks of the Haar trimmed-mean formula, not zeta tests."""
from math import cos,sin,pi,floor
from cmath import exp
def sig(s,p,u,start):
    h=p*cos(s)
    return -h*exp(1j*u*h)+1/(1+(s+start)**2)
n=50000
count=0
for p in (.2,1.):
    for u in (0.,2.,23.):
        # Midpoint samples on one circle; the tiny continuous perturbation
        # models a decaying contribution far along the orbit.
        cost=sorted(abs(sig(2*pi*(k+.5)/n,p,u,1000))**2 for k in range(n))
        for kappa in (.1,.25,.4,.9,1.):
            k=floor(n*kappa)
            obs=sum(cost[:k])/k
            expected=p*p/2*(1-sin(pi*kappa)/(pi*kappa))
            assert abs(obs-expected)<2.1e-6
            count+=1
print('Haar trimmed-energy examples (synthetic, with decaying correction):',count)
"""Exact simplex/divided-difference fixtures and finite moment bounds, not zeta tests."""
from fractions import Fraction as Q
from math import comb,factorial,exp
def dd(nodes,ys):
    y=ys[:]
    for k in range(1,len(nodes)):
        y=[(b-a)/(nodes[i+k]-nodes[i]) for i,(a,b) in enumerate(zip(y,y[1:]))]
    return y[0]
count=0
for n in range(1,10):
    for gap in ('0.25','0.00001','0.000000000001'):
        nodes=[Q(0)]+[Q(1)+j*Q(gap) for j in range(n)]
        def f(x):
            r=1+x*x
            for y in nodes[1:]: r*=x-y
            return r
        t=dd(nodes,[f(x) for x in nodes])
        p=Q(1)
        for y in nodes[1:]:p*=-y
        assert t*p==f(0)
        count+=1
for n in (2,5,11,40):
    u=2.0**(-n)/7
    val=sum((k+1)**n*u**k/factorial(k) for k in range(24))
    assert val<=exp((2**n)*u)
print('Exact divided-difference identities with clustered samples:',count)
print('Finite convolution-moment majorant examples:',4)
# Separate audit: extremal subset bound against direct combinatorial enumeration.
from itertools import combinations
from fractions import Fraction
fixtures=0
for cs in ([0,0,1,4,9],[1,1,1,1],[2,2,3,5,5,8,13]):
    for k in range(1,len(cs)+1):
        best=min(Fraction(sum(v),len(v)) for j in range(k,len(cs)+1) for v in combinations(cs,j))
        hinge=max(t-Fraction(sum(max(0,t-x) for x in cs),k) for t in cs)
        assert hinge==best==Fraction(sum(sorted(cs)[:k]),k)
        fixtures+=1
print('Exact deletion/hinge minima with ties:',fixtures)
# Distinct Fourier atoms incl. integer relations, and a full-grid Parseval check.
import cmath
tcount=0
for freq,w in [([0,1,-1,3],[1,2j,2j,3-1j]),([1,2,5],[1,1,1]),([-3,0,2],[2-4j,1j,-3])]:
    for n in (32,127,256):
        vals=[sum(d*cmath.exp(2j*pi*k*j/n) for k,d in zip(freq,w)) for j in range(n)]
        assert abs(sum(abs(v)**2 for v in vals)/n-sum(abs(d)**2 for d in w))<1e-11
        tcount+=1
print('Fourier cross-term cancellation fixtures:',tcount)
