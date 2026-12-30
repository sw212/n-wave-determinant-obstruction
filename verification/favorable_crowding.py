#!/usr/bin/env python3
from fractions import Fraction as F
from math import comb,exp,log,pi,cos,cosh,sqrt,sin
from random import Random
rng=Random(192688)
def coeff(roots):
    a=[F(1)]
    for r in roots:
        a=[v-w*r for v,w in zip([F(0)]+a,a+[F(0)])]
    return a
def norm(a):
    return sum(a[i]*a[j]*F(2,i+j+1) for i in range(len(a)) for j in range(len(a)) if not (i+j)%2)
N=0
for k in range(21):
 for z in range(12):
    roots=[F(rng.randint(-800,800),101) for j in range(k)] if z%3==0 else [F(z,9)]*k
    a=coeff(roots)
    sharp=F(2,2*k+1)/F(comb(2*k,k),2**k)**2
    assert a[-1]==1 and norm(a)>=sharp>=F(2,2*k+1)/4**k
    N+=1
print('Exact extremal norm audit:',N,'rational root sets (including all roots coincident).')
N=0
for k in range(9):
 for mul in [4.,8.3,12.]:
    h=mul*(k+1);r=sqrt(h*(k+1));a=.5-(k+1)/h
    for pos in [[0]*k,[h*(rng.random()*2-1) for j in range(k)],[h*.99999]*k]:
        # Integrate the central part only; rescale exponential for stability.
        def integr(u):
            c=cosh(a*sqrt(h*h-u*u))*exp(-h/2)
            w=c*c*((sin(u/h)/(u/h)) if u else 1.)**2
            for v in pos:w*=sin((u-v)/h)**2
            return w
        n=1024;step=2*r/n
        v=step/3*(integr(-r)+integr(r)+sum((4 if j%2 else 2)*integr(-r+j*step) for j in range(1,n)))/sqrt(h)
        b=exp(-3*(k+1))*sqrt(k+1)/(4*(2*k+1))*(9*(k+1)/(100*h))**k
        assert v>=b>=exp(-8*(k+1)-k*log(h/(k+1)))
        for j in range(15):
            u=h*(1+10**rng.uniform(-4.,3.))
            w=(cos(a*sqrt(u*u-h*h))*sin(u/h)/(u/h))**2
            for t in pos:w*=sin((u-t)/h)**2
            assert w<=(h/u)**2*(1+1e-12)
        N+=1
print('Localized notch tests:',N,'integrated central masses and',N*15,'exterior envelopes.')
for eps in [.0001,.001,.01,.1,1.,10.]:
 z=1/8
 while 8*z+z*log(1/z)>=eps/(2+eps):z/=2
 assert (1+eps/2)*(1-8*z-z*log(1/z))>1
print('Entropy margin near the logarithmic threshold: 6 values, epsilon=0.0001 through 10.')


# Independent checks: construct Legendre polynomials by their recurrence and
# integrate their moments exactly, without choosing the notch locations.
def scale(a,c):return [c*x for x in a]
def minus(a,b):return [(a[i] if i<len(a) else F(0))-(b[i] if i<len(b) else F(0)) for i in range(max(len(a),len(b)))]
older=[F(0)];cur=[F(1)];nMom=0
for k in range(27):
    for j in range(k):
        val=sum(co*F(2,i+j+1) for i,co in enumerate(cur) if (i+j)%2==0)
        assert val==0;nMom+=1
    assert norm(cur)==F(2,2*k+1)
    assert cur[-1]==F(comb(2*k,k),2**k)
    nxt=scale(minus([F(0)]+scale(cur,2*k+1),scale(older,k)),F(1,k+1))
    older,cur=cur,nxt
print(nMom, 'independent exact lower-moment identities; 27 norm and 27 leading-coefficient identities.')
xs=[2,3,5,9,15,24,27,37,60,63,80,103,105,109,123,141,143,174,200]
nSpan=0
for k in range(len(xs)-1):
    by=[[] for _ in range(k+1)]
    for i in range(len(xs)-k-1): by[i%(k+1)].append((xs[i],xs[i+k+1]))
    for parts in by:
        assert all(b<=c for (a,b),(c,d) in zip(parts,parts[1:]))
    for i in range(len(xs)-k-1):
        lo,hi=xs[i],xs[i+k+1];assert sum(lo<s<hi for s in xs)==k; nSpan+=1
print(nSpan,'open spans have exact interior count and disjoint color interiors, including consecutive shared endpoints.')
from math import log1p
hits=0
for k in range(61):
 for ratio in (4.,4.001,5.,32.,2**15):
    h=(k+1)*ratio;r=sqrt(h*(k+1))
    # Compare logarithms rather than integrated values to avoid underflow.
    pre=h-3*(k+1)+.5*log(k+1)-log(4*(2*k+1))+k*log(9/(100*ratio))
    post=h-8*(k+1)-k*log(ratio)
    assert pre >= post and (1-2/ratio)*sqrt(h*h-r*r)>=h-3*(k+1)-1e-7
    hits+=1
print(hits,'log-domain comparisons at and above h=4(k+1), k=0 through 60.')
