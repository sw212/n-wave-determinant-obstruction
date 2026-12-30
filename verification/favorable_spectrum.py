#!/usr/bin/env python3
"""Finite diagnostics for §83. The asymptotic/representation theorems are analytic.
Python 3 standard library only. Assertions must remain enabled.
"""
from cmath import exp
from math import cos, sin, pi, sqrt, exp as rexp, log, floor
from random import Random
from collections import Counter
r=Random(830261230)
def sinc(t):
    return sin(t)/t if t else 1.
def kt(t):
    return .5*sinc(t/2)**2
def quad(fn,a,b,n=512):
    h=(b-a)/n
    return h/3*sum((1 if j in (0,n) else (4 if j%2 else 2))*fn(a+j*h) for j in range(n+1))
def gram(x,m,g):
    return sum(u*v*g(a-b) for a,u in zip(x,m) for b,v in zip(x,m))
def cells(x,m):
    tab=Counter()
    for a,u in zip(x,m):tab[floor(a)]+=u
    return sum(u*u for u in tab.values())
# Upper convolution Schur constant bounded using integral tail of a Gaussian.
# For d>=2, sum_{n>=1} exp(-n²/4)<=integral_0^infty exp(-x²/4)dx=sqrt(pi).
C=rexp(1)*sqrt(pi)*(3+2*sqrt(pi)); c=1-cos(1)
for case in range(500):
    n=r.randrange(1,14)
    x=[round(r.uniform(-45,80),2) for _ in range(n)]
    m=[r.random()+.0001 for _ in range(n)]
    l=cells(x,m); G=gram(x,m,sinc); T=gram(x,m,kt)
    assert c*l<=T+1e-12 and T<=G+1e-12 and G<=C*l+1e-12
    if case%10==0:
        q=quad(lambda u:abs(sum(w*exp(1j*u*z) for w,z in zip(m,x)))**2,0,1,4096)
        assert abs(G-q)<1e-7
print('Cell estimates: 500 positive atomic fixtures; 50 independent time-domain Gram integrals.')
# Analytic taper law checked by two unrelated quadratures (time vs frequency).
def raw(a,b,x):
    return (exp(1j*b*x)-exp(1j*a*x))/(1j*x) if x else b-a
pairs=0
for a in [1.01,2.4,6.9,14,26]:
    for L in [.2,2.4,7.5,20]:
        b=a+L
        norm=quad(lambda x:abs((1-x)*raw(a,b,x))**2,0,1,512)
        assert norm<=pi*L
        for t in [-21.25,-8.25,0,a,a+.01,a+L/2,b,b+1.25,b+5.25,b+62.25]:
            w=quad(lambda v:kt(v-t),a,b,512)
            z=quad(lambda x: ((1-x)*raw(a,b,x)*exp(-1j*t*x)).real,0,1,1024)
            assert abs(w-z)<9e-7 and 0<=w<=pi
            d=max(a-t,0,t-b)
            if d>0:assert w<=min(pi,2/d)+1e-9
            pairs+=1
print('Taper: 20 norm and',pairs,'time/frequency transform comparisons, including both endpoints.')
# Cleared interior gap: generate arbitrary profiles with both support tails.
# Compare measured test correlation with the exact sum of weights and
# the cell-Cauchy estimate, using the global C/(1+d) leakage bound.
cases=0
for a in [8,25,100,1000,10000]:
    for rat in [1.5,2,4,8]:
        p=1+(rat-1)/3; q=1+2*(rat-1)/3
        # Avoid oscillatory numerical quadrature here: bound W using the
        # antiderivative of 2/u² on each side, valid at every point.
        for _ in range(35):
            x=[a-r.random()*a for i in range(14)]+[rat*a+r.random()*a for i in range(14)]
            m=[r.random() for _ in x]; bins=Counter()
            for y,mj in zip(x,m):bins[floor(y)]+=mj
            def major(y):
                l=min(abs(y-p*a),abs(y-q*a)); h=max(abs(y-p*a),abs(y-q*a))
                return min(pi,2*(1/l-1/h)) if l else pi
            W=sum(v*major(y) for v,y in zip(m,x))
            hsum=0
            for k in bins:
                # Nearest allowed point in occupied cell to the interior band.
                if k<=a:near=min(k+1,a)
                else:near=max(k,rat*a)
                hsum+=major(near)**2
            assert W<=sqrt(cells(x,m)*hsum)+1e-10
            cases+=1
print('Gap leakage: cell Cauchy bound in',cases,'two-tail fixtures across five scales.')
# Uniqueness regularization: for signed measures at fixed finite supports,
# (1-i d/dx)^2 applied to their regularized transform restores raw moments.
u=0
for _ in range(80):
    y=[r.random()*17 for j in range(9)]; m=[r.uniform(-1,1) for j in y]
    for x in [.01,.23,.5,.75,.99]:
        fk=[sum(v*exp(1j*t*x)*(1j*t)**n/(1+t)**2 for v,t in zip(m,y)) for n in range(3)]
        orig=sum(v*exp(1j*t*x) for v,t in zip(m,y))
        assert abs(fk[0]-2j*fk[1]-fk[2]-orig)<4e-15
        u+=1
print('Regularized-transform differential identity:',u,'signed-measure data.')
# R>1 endpoint maximizer, with a direct scalar search independent of derivative bisection.
lo,hi=2.,8.
for _ in range(65):
    a=(lo+hi)/2
    if log(a)<2-2/a:lo=a
    else:hi=a
rstar=(lo+hi)/2
def bound(q):return log(q)/sqrt(pi*(q-1))
sstar=bound(rstar)
for R in [1.01,1.3,1.9,2,3.8,4.99,13,35]:
    calc=max(bound(1+(R-1)*j/50000) for j in range(1,50001))
    assert abs(calc-bound(min(rstar,R)))<4e-9
print('Missing-band optimum: eight direct meshes checked; r*=%.9f, c*=%.9f.'%(rstar,sstar))
# A nonoptimal lacunary feasible profile with infinite mass but finite norm:
# its tones at distinct integer multiples of pi are orthogonal in the real Hilbert space.
for j in range(1,14):
    y=[pi*2**k for k in range(j)];m=[1/(k+1) for k in range(j)]
    assert abs(gram(y,m,sinc)-sum(v*v for v in m))<1e-12
print('Lacunary counterexample to genericity of the optimum band law: 13 finite orthogonal truncations.')
# Independently appended verification: no random state or functions reused.
from math import floor as cell, pi as circle, cos as cost, sin as sint
from cmath import exp as phase
from collections import defaultdict
def values(q):
    d=defaultdict(float)
    for k,j in q:d[k]+=j
    return sum(v*v for v in d.values())
def integral(z):
    n=len(z)-1
    return (sum(z)-.5*(z[0]+z[-1]))/n
ncase=0
for h in [0,.001,.1,.499999999,.5,.500000001,.9999]:
    for s in [0,1e-8,-1e-8,-.25,1.5]:
        y=[j*.5+s for j in range(-6,11)]; w=[1+(j%4)/7 for j in range(len(y))]
        bins=values([(cell(t-h),v) for t,v in zip(y,w)])
        G=integral([abs(sum(v*phase(1j*t*i/1536) for t,v in zip(y,w)))**2 for i in range(1537)])
        assert (1-cost(1))*bins <= G and G < 32*bins
        ncase+=1
print('Independent audit: %d translated partitions, with exact and bilateral boundary atoms.'%ncase)
for delta in [.5,.2,.08,.01,.001]:
    for mass in [.3,1,7]:
        base=[-5,0,3.55,9]; weights=[mass,1,1.5,.7]
        vals=[]
        for j in range(513):
            x=j/512
            raw=sum(w*phase(1j*t*x) for w,t in zip(weights,base))
            sm=sum(w*phase(1j*t*x)*(sint(delta*x)/(delta*x) if x else 1) for w,t in zip(weights,base))
            vals.append(abs(sm-raw)**2)
        assert integral(vals)**.5 < delta**2*sum(weights)/6
print('Independent audit: 15 weak-to-strong compact positive mollifications.')
for cutoff in [1,3,7,15,31,63]:
    end=96
    v=[sum(phase(2j*circle*n*x/257)/n for n in range(cutoff+1,end+1)) for x in range(257)]
    assert abs(sum(abs(z)**2 for z in v)/257 - sum(n**-2 for n in range(cutoff+1,end+1)))<1e-12
    assert sum(1/n for n in range(1,end+1)) >= log(end+1)
print('Independent audit: six exact-period Fourier truncation identities with divergent harmonic mass.')
