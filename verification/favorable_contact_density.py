#!/usr/bin/env python3
"""Finite diagnostics for the candidate section, Python 3 standard library."""
from math import sin, cos, pi, sqrt, log
from cmath import exp
from random import Random
rng=Random(841626)
def sinc(u): return sin(u)/u if u else 1.
def dot(a,b):return sum(u*v for u,v in zip(a,b))
def ortho(rows):
    bs=[]
    for v in rows:
        v=v[:]
        for _ in range(2):
            for u in bs:
                t=dot(u,v);v=[b-t*a for a,b in zip(u,v)]
        h=sqrt(dot(v,v))
        if h>2e-10:bs.append([t/h for t in v])
    return bs
def basis(c,t):return [sinc((t-z)/2)/sqrt(2*pi) for z in c]
def trapez(vec):return (sum(vec)-.5*(vec[0]+vec[-1]))/(len(vec)-1)
tot=trace=tzero=0
for K in [4,7,10]:
    c=[2*pi*(3+j) for j in range(K)]
    for p in [1,2,3]:
        nodes=[2*pi*(3+k*K/p)+rng.uniform(-1.3,1.3) for k in range(p)]
        B=ortho([basis(c,t) for t in nodes]); assert len(B)==p
        P=[[float(i==j)-sum(v[i]*v[j] for v in B) for j in range(K)] for i in range(K)]
        def weight(t):
            v=basis(c,t)
            return dot(v,[dot(a,v) for a in P])
        def time(x):
            if x>=1:return 0j
            return (1-x)*sum(P[j][k]*exp(.5j*(c[j]+c[k])*x)*sinc(.5*(c[j]-c[k])*(1-x)) for j in range(K) for k in range(K))
        for t in nodes: assert abs(weight(t))<2e-15
        assert abs(sum(P[j][j] for j in range(K))-(K-p))<2e-13
        assert abs(time(0)-(K-p))<2e-13 and time(1)==0
        T=[time(i/2048) for i in range(2049)]
        assert trapez([abs(v)**2 for v in T])<=(K-p)*.5 +1e-10
        for t in nodes + [c[0]-5.5,c[-1]+1.2,c[0]+.9,c[K//2],c[0]+10.1]:
            recovered=trapez([(u*exp(-1j*t*i/2048)).real for i,u in enumerate(T)])
            assert abs(recovered-pi*weight(t))<8e-6
            assert -1e-14 <= weight(t) <= (2*pi)**-1+1e-14
            tot+=1
        for j in range(160):
            q=rng.randrange(1,7)*2*pi
            t=rng.choice([c[0]-q,c[-1]+q])+rng.random()
            dist=min(abs(t-u) for u in c)
            assert weight(t)<=min(1/(2*pi),2*K/(pi*dist*dist))+1e-14
            trace+=1
        tzero+=p
print(f'Projected Shannon tests: nine finite spans, {tzero} real evaluation zeros, {tot} direct time-inversion checks, {trace} far-tail bound checks.')
# Cardinal isolators for R=cos(t)-1. R(t)/(t-z)^2=-sinc((t-z)/2)^2/2.
# Its real time-domain test is -(1-x)exp(izx); integrate against a real-weight profile.
ys=[2*pi*j for j in [-3,-1,0,1,3,7]]
m=[.37,-.92,.1,1.45,.21,1.25]; allj=list(range(-3,9))
g=[sum(v*exp(1j*t*i/4096) for t,v in zip(ys,m)) for i in range(4097)]
for j in allj:
    s=2*pi*j; v=[-(1-i/4096)*exp(1j*s*i/4096) for i in range(4097)]
    a=-2*trapez([(q*p.conjugate()).real for q,p in zip(g,v)])
    expected=sum(w for y,w in zip(ys,m) if abs(y-s)<1e-12)
    assert abs(a-expected)<1e-11
print('Full-line contact isolation: 12 exact finite-frequency recovery fixtures, including six absent tones.')
# Finite spectral-window optimization using nonnegative disjoint-bin weights and direct integration.
tests=0
for edges in [[(1,1.8)],[(1,2),(4,9)],[(1.2,1.8),(2.3,6.1),(8,25)]]:
    optimal=sqrt(sum(1/a-1/b for a,b in edges)/pi)
    for n in [2,8,32,128,512]:
        # Coefficients are averages of 1/s on a bin. Square of the test value
        # is below continuous optimum; monotone refinement via nested projections.
        val=0.
        for a,b in edges:
            h=(b-a)/n
            for j in range(n):
                y=a+j*h
                val+=log((y+h)/y)**2/h
        v=sqrt(val/pi)
        assert v <= optimal+1e-12
        if n>2: assert v > prev
        prev=v;tests+=1
    assert (optimal-v)/optimal<1e-5
print('Weighted missing masks: %d positive finite-bin dual checks on one, two or three disjoint intervals.'%tests)
print('Asymptotic constants: density %.9f, sqrt(n)-error lower %.9f, upper-cap lower %.9f.'%(1/(2*pi),1/(2*sqrt(2)*pi),1/sqrt(pi)))

# Independent replay: analytic Hermitian inverse transforms, unequal multiple
# zeros on a nonlattice pair. The eighth convolution of Unif[-1/8,1/8]
# has transform sinc(y/8)^8. Multiplying its transform by y corresponds
# to -i times the time derivative; reflection avoids spline cancellation.
from math import comb, factorial
def deriv(x,k):
    z=4*(1-abs(x)); s=sum((-1)**j*comb(8,j)*max(z-j,0.)**(7-k) for j in range(5))
    return (-1 if x>0 and k%2 else 1)*4**(1+k)*s/factorial(7-k)
def shifted(x,r,m):
    return -sum(comb(m,k)*(-r)**(m-k)*(-1j)**k*deriv(x,k) for k in range(m+1))
def S(w): return sinc(w/8)**8
cases=0
for a,b in [(-1.125,2.25),(-3.7,-.39),(1.2,3.8)]:
    # R(t)=-(t-a)^2(t-b)^4*sinc(t/8)^8. The two cardinal tests
    # are inverses of -(t-b)^4*S and -(t-a)^2*S respectively.
    for keep,kill,m in [(a,b,4),(b,a,2)]:
        M=4096
        v=[2*shifted(i/M,kill,m) for i in range(M+1)]
        def integral(t):
            q=[(p*exp(-1j*t*i/M)).real for i,p in enumerate(v)]
            return (q[0]+q[-1]+4*sum(q[1:-1:2])+2*sum(q[2:-1:2]))/(3*M)
        for t in (a,b,8*pi,-8*pi,16*pi,keep+.41,kill-.37):
            expected=-(t-kill)**m*S(t)
            assert abs(integral(t)-expected)<4e-9*max(1.,abs(expected))
            cases+=1
        H=-(keep-kill)**m*S(keep)
        got=(2.7*integral(keep)-4.5*integral(kill)+.77*integral(8*pi))/H
        assert abs(got-2.7)<2e-8
        cases+=1
print(f'Independent nonlattice cardinal replay: {cases} two-/four-fold spline-transform and signed mass-isolation checks (Simpson on 4,096 subintervals).')
# Closed-form tail integral comparing the restricted unit-cell fourth-power
# sum with its coarse envelope for arbitrary shifts of both band boundaries.
audit=0
for T in (50.,131.,404.,1e3,1e4):
    for eta in (.04,.13,.31):
        for shift in (.01,.47,.995):
            K=T/(2*pi); h=eta*T
            bound=2*K*K*(2/h**4+1/(3*h**3))
            val=0.
            for f in (shift,1-shift):
                val+=K*K/h**4
                val+=K*K*sum((h+f+j)**-4 for j in range(2000))
                val+=K*K/(3*(h+f+1999)**3)
            assert val<=bound*(1+1e-8)
            audit+=1
print(f'Independent boundary-cell leakage: {audit} offset/scale fixtures; far infinite tails closed by the integral test.')
