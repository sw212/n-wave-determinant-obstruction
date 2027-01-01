#!/usr/bin/env python3
"""Finite algebra and numerical diagnostics, not a verification of RH."""
import math,cmath,itertools
from fractions import Fraction as Q
import mpmath as mp
mp.mp.dps=34
# Independent Fourier transform calculation via a 4-box cardinal B-spline.
def B4(s,der):
    return sum(Q((-1)**j*math.comb(4,j)*max(Q(0),s+4-2*j)**(3-der),16*math.factorial(3-der)) for j in range(5))
def phihat_without_2pi(s): return B4(s,0)+B4(s,2)/25
assert 2*phihat_without_2pi(Q(0))==Q(97,150)
for k in range(-96,97):
    t=Q(k,12); v=phihat_without_2pi(t)
    assert v==phihat_without_2pi(-t)
    if abs(t)>=4: assert v==0
print("PASS 193 exact spline transform/support checks; minorant area = 97*pi/150.")
def sinc(t): return math.sin(t)/t if t else 1.
for j in range(-2000,2001):
    x=j/37
    assert (1-x*x/25)*sinc(x)**4<=int(abs(x)<=5)+1e-14
print("PASS 4001 signed window-minorant probes.")
# Numerical Fourier transforms by integrating on oscillation-separated panels;
# bound tail by 2/(3T^3)+2/(25T), using |sin|<=1.
for s in [0,.5,1.25,2.,3.5,4.,5.25]:
    T=16*mp.pi
    integrand=lambda t:(1-t*t/25)*mp.sinc(t)**4*mp.cos(s*t)
    val=2*mp.quad(integrand,[j*mp.pi for j in range(17)])
    u=phihat_without_2pi(Q(s))
    assert abs(val-2*mp.pi*u.numerator/u.denominator)<=2/(3*T**3)+2/(25*T)+mp.mpf('1.e-20')
print("PASS 7 independent quadratures of Fourier transform versus exact spline, with analytic truncation tails.")
# Integrated deletion budget, clipped intervals, variable multiplicities.
cases=0
for width in [Q(1,8),Q(1,2),Q(7,4)]:
 for orb in itertools.combinations(range(-2,9),4):
  nodes=[Q(t,2) for t in orb]
  for mask in range(1,16):
   er=[(x,1+(i*3+mask)%5) for i,x in enumerate(nodes) if mask>>i&1]
   a,b=Q(-1,4),Q(11,4)
   p=sorted(set([a,b]+[x+k*width/2 for x,m in er for k in (-1,1) if a<x+k*width/2<b]))
   integral=sum((v-u)*sum(m for x,m in er if abs((v+u)/2-x)<=width/2) for u,v in zip(p,p[1:]))
   exact=sum(m*max(0,min(b,x+width/2)-max(a,x-width/2)) for x,m in er)
   assert integral==exact and exact**2<=width**2*len(er)*sum(m*m for _,m in er)
   cases+=1
print(f"PASS {cases} exact continuous-window deletion integrations, including interval-end losses.")
# Normalization and cost of a sine product: layer-cake counts computed independently.
count=0
for jj in itertools.combinations(range(-6,7),4):
 for d in jj:
  for T in (2,4,8):
   dists=sorted(abs(i-d) for i in jj if 0<abs(i-d)<=T)
   cuts=sorted(set(dists+[T]))
   layer=sum(sum(x<=a for x in dists)*math.log(b/a) for a,b in zip(cuts,cuts[1:]))
   assert abs(layer-sum(math.log(T/x) for x in dists))<1e-12
   prod=math.prod(sinc(x/T)*x/T for x in dists)
   assert prod+1e-15>=math.exp(-layer)*math.sin(1)**len(dists)
   for i in jj:
    if 0<abs(i-d)<=T:
     assert math.prod(math.sin((i-y)/T) for y in jj if 0<abs(y-d)<=T)==0
   count+=1
print(f"PASS {count} sine-product zero sets, normalization bounds and independent layer-cake sums.")
# Exact interpolation on independently generated rational separated clouds
cnt=0
for n in range(2,10):
 for shift in range(6):
  xs=[Q(i*5+(i*i+shift*i)%4,13) for i in range(n)]
  z=Q(5*n+2,29)
  L=max(xs[-1],z)+1; delta=Q(2,13)
  assert all(b-a>=delta for a,b in zip(xs,xs[1:]))
  cf=[math.prod((z-v)/(x-v) for v in xs if v!=x) for x in xs]
  assert sum(abs(c) for c in cf)<=(2*L/delta)**(n-1)/math.factorial(n-1)
  for m in range(n): assert sum(c*x**m for c,x in zip(cf,xs))==z**m; cnt+=1
print(f"PASS {cnt} rational interpolation moments plus separated-node coefficient-sum bounds.")
