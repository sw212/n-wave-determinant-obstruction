"""Finite illustrative exact and Fourier fixtures for the proposed phase moment budget, not a proof of the compactness limit."""
from fractions import Fraction as Q
from itertools import product
from cmath import exp
from math import pi, sqrt, cosh
def avg_pow(q,atoms,n,r):
    # Direct finite character averaging versus resonance; integer pairs.
    grid=((j,k) for j in range(q) for k in range(q))
    z=sum((sum(weight*exp(2j*pi*((a-n)*j+b*k)/q) for a,b,weight in atoms))**r for j,k in grid)/(q*q)
    resonant=Q(0)
    for idx in product(atoms,repeat=r):
        d=sum(x for x,y,w in idx)-r*n; e=sum(y for x,y,w in idx)
        if d%q==0 and e%q==0:
            v=Q(1)
            for x,y,w in idx:v*=w
            resonant+=v
    assert abs(z-float(resonant))<1e-11 and resonant>=0
ct=0
for q in (7,11,19):
    for subset in ([(3,0,Q(1,5)),(2,1,Q(1,4)),(1,-1,Q(3,10))],[(0,0,Q(1,10)),(3,2,Q(1,6)),(-1,-1,Q(1,4)),(4,-1,Q(2,7))]):
        for n in range(-3,4):
            for r in range(1,6):
                avg_pow(q,subset,n,r);ct+=1
print("Positive resonant moment identities checked directly:",ct)
# Exact rational budget inversions, no finite-height/zeta data.
ct=0
for t in [Q(j,31) for j in range(1,120)]:
    m=1+t+t*t/8
    R=sqrt(16+8*(float(m)-1))-4
    assert abs(float(t)-R)<1e-12
    for tau in (.02,.13,.57,1.3):
        linear=(1+cosh(2*tau))/2
        assert abs(linear-cosh(tau)**2)<1e-13
        ct+=1
print("Mass-bound inverse and moment-weight identities:",ct)
# Independent exact binomial Fourier coefficients of cos^(k+1) at Taylor orders 0..8.
from math import comb, factorial
ct=0
iterated={0:Q(1)}
for k in range(9):
    updated={}
    for n,x in iterated.items():
        for d in (-1,1):updated[n+d]=updated.get(n+d,Q(0))+x/2
    iterated=updated
    for n in range(-11,12):
        i=k+1+n
        expected=Q(comb(k+1,i//2),2**(k+1)) if i%2==0 and 0<=i<=2*(k+1) else 0
        assert iterated.get(n,0)==expected
        ct+=1
    if k==2:assert -iterated[3]/factorial(k)==-Q(1,16)
    if k==1:assert iterated[0]==Q(1,2) and iterated[2]==Q(1,4)
print("Exact low-mode Taylor and convolution identities:",ct)
# Necessary reflected-event bound, using rational real/imaginary coefficients.
ct=0
for j in range(1,41):
    k=Q(j,83); L=max(Q(1),2*k/(1-2*k))
    for t in map(Q,range(1,8)):
        for r in (1,2):
            # h^r at the minimum compatible with domination and the moment sign.
            hpow=L*t**r
            assert (1-2*k)*hpow-2*k*t**r>=0
            assert hpow>=t**r
            if k>Q(1,4):assert (1-2*k)*hpow==2*k*t**r
            ct+=1
print("Exact reflected-event, complement and amplitude inequalities:",ct)
