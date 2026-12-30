#!/usr/bin/env python3
"""Finite diagnostics for mesoscopic contact counting; standard Python 3."""
from math import sin, cos, pi, sqrt, sinh, exp, ceil,floor,log
import cmath
from random import Random
rng=Random(851726)
def sinc(u): return sin(u)/u if u else 1.
def bw(a,h,u):
    w=u*u-h*h
    if w>=0: return sinc(a*sqrt(w))
    z=a*sqrt(-w); return sinh(z)/z
def i0(x):
    v=1.; s=1.
    for k in range(1,151):
        v*=(x/(2*k))**2; s+=v
        if v<1e-18*s: break
    return s
def simpson(v,h):return h*(v[0]+v[-1]+4*sum(v[1:-1:2])+2*sum(v[2:-1:2]))/3
n0=0
for a in [.1,.25,.5]:
    for h in [3.,7.,19.,36.]:
        n=4096
        vals=[i0(h*a*sqrt(max(0.,1-(i/n)**2))) for i in range(n+1)]
        for u in [-1.4*h,-.9*h,0.,h-.000001,h,h+.000001,h+6.5]:
            got=simpson([v*cos(u*a*i/n) for i,v in enumerate(vals)],1/n)
            expected=bw(a,h,u)
            assert abs(got-expected) < 1e-9*max(1.,abs(expected),bw(a,h,0)*1e-4)
            n0+=1
print(f'Kaiser/sphere transform: {n0} independent scalar I0 time integrals against the entire frequency window, including both sides of the removable cutoff.')

# Complex step-function spectra on [-1/2,1/2]. Compute exact Fourier sample
# integrals, compare partial lattice sum with exact periodized-energy integral.
n1=0
for B in [.5,.53,.74,.98,1.]:
    for case in range(3):
        data=[complex(rng.uniform(-1,1),rng.uniform(-1,1)) for _ in range(8)]
        L=.125
        edges=[-.5+j*L for j in range(9)]
        def F(x):
            if -.5<=x<.5:return data[min(7,int(8*(x+.5)))]
            return 0.
        breaks=sorted({0.,B}|{round((x%B),12) for x in edges if .000000001<x%B<B-.000000001})
        val=0.
        for aa,bb in zip(breaks,breaks[1:]):
            m=(aa+bb)/2
            val+=(bb-aa)*abs(sum(F(m+j*B) for j in range(-2,3)))**2
        val*=B/(2*pi)
        energy=L*sum(abs(v)**2 for v in data)
        assert val <= B*energy/pi+1e-13
        def sample(t):
            return sum(L*v*cmath.exp(-1j*t*(x+.5*L))*sinc(t*L/2) for v,x in zip(data,edges))/sqrt(2*pi)
        m=1800
        partial=sum(abs(sample(2*pi*j/B))**2 for j in range(-m,m+1))
        # Sum of exact interval integrals beyond |k|=m is O(m^-1).
        tail=(sum(abs(v) for v in data))**2*B**2/(pi**3*m)
        assert -3e-13 <= val-partial <= tail+5e-13
        n1+=1
print(f'Periodized evaluation bound: {n1} complex fixtures with partial sums over 3,601 exact samples and explicit analytic tails.')

n2=n3=0
for X in [120.,381.,2500.,31000.,1.e6]:
    Q=5*log(2+X)
    for L in [1.,X**.5,8*Q*.99,8*Q,16*Q,X]:
        if L>X: continue
        low=L/(2*pi)-sqrt(2*Q*L)/pi-1.
        if L<8*Q:
            assert low<0
            continue
        theta=sqrt(2*Q/L); B=1-theta; h=Q/theta
        assert B>=.5-1e-15 and h<=L/4+1e-10
        j0=ceil((X+h)*B/(2*pi));j1=floor((X+L-h)*B/(2*pi))
        K=max(0,j1-j0+1); assert K>=low-1e-10
        # Test subset of centers at very high scale; numerical sinc cardinal
        # samples use relative lattice differences to avoid cancellation.
        js=sorted({j0,j0+1,(j0+j1)//2,max(j0,j1-1),j1})
        for j in js:
            for k in js:
                u=2*pi*(k-j)/B
                p=sinc(B*u/2)*bw(theta/2,h,u)/bw(theta/2,h,0)
                assert abs(p-float(j==k))<1e-12
                n2+=1
            for z in [X-.0001,X-20,X+L+2,X+L+28]:
                u=z-2*pi*j/B
                dist=max(0.,X-z,z-X-L)
                lhs=abs(sinc(B*u/2)*bw(theta/2,h,u)/bw(theta/2,h,0))
                rhs=2/(B*(h+dist))/bw(theta/2,h,0)
                assert lhs<=rhs*(1.+1e-10)
                n3+=1
print(f'Mesoscopic design: {n2} cardinal values, {n3} exterior leakage checks, with actual integer rounding and varying intervals.')

n4=n5=0
for h in [4.,5.3,12.,31.,62.,128.]:
    n=4096;s=sqrt(h)
    m0=2*simpson([bw(.5,h,s*i/n)**2 for i in range(n+1)],s/n)
    assert m0 >= .3*exp(h)*h**(-1.5)
    for i in range(220):
        r=10**rng.uniform(-6.,3.)
        w=bw(.5,h,h+r)**2
        assert w<=min(1.,4/(2*h*r+r*r))*(1+1e-9)
        n4+=1
    n5+=1
print(f'Gap window: {n5} central-mass integrations and {n4} exterior square-envelope checks.')
print('Analytical targets, not fitted outputs: gap <= 2 log s + 3 log log s + O(1); local lower density 1/(2*pi) on L/log X -> infinity.')

# Different derivation: equality of each mixed Taylor coefficient in u,h,
# from the displayed I0 integral versus sinh(z)/z.
from fractions import Fraction as F
from math import comb, factorial, atan2
n_mom=0
for n in range(16):
    for k in range(17):
        integ=sum(F((-1)**j*comb(k,j), 2*n+2*j+1) for j in range(k+1))
        lhs=integ/(4**k*factorial(k)**2*factorial(2*n))
        assert lhs==F(comb(n+k,n),factorial(2*n+2*k+1))
        n_mom+=1
print('Independent sphere transform:',n_mom,'exact mixed Taylor coefficient identities in squared frequency and width.')

# Orthogonal sampling is neither assumed nor needed: direct time-domain
# Gram for a two-notch vector using the actual convolution kernel.
n_gram=0
for B,h in [(.5,6.5),(.66,9.),(.93,15.)]:
    a=(1-B)/2.; c=[2*pi*j/B for j in [1,2,3]]
    def psi(j,t): return sinc(B*(t-c[j])/2)*bw(a,h,t-c[j])/bw(a,h,0)
    for u,v in [(c[0]+.3,c[1]+.7),(c[1]-.8,c[2]+.4)]:
        G=[psi(j,u) for j in range(3)];H=[psi(j,v) for j in range(3)]
        z=[G[(j+1)%3]*H[(j+2)%3]-G[(j+2)%3]*H[(j+1)%3] for j in range(3)]
        norm=sum(w*w for w in z)
        assert norm>1.e-3 and max(abs(sum(z[j]*psi(j,x) for j in range(3))) for x in [u,v])<1.e-12
        # Inverse Fourier convention: psi(t)=int F(x)e^(-itx) dx.
        def ft(x):
            l=max(-a,x-B/2);r=min(a,x+B/2)
            if l>=r:return 0.
            N=20
            return simpson([i0(h*sqrt(max(0.,a*a-(l+(r-l)*k/N)**2))) for k in range(N+1)],(r-l)/N)/(B*2*a*bw(a,h,0))
        cuts=sorted({-.5,-B/2+a,B/2-a,.5})
        energy=0.
        for l,r in zip(cuts,cuts[1:]):
            N=256
            def integrand(x):return ft(x)**2*abs(sum(z[j]*cmath.exp(1j*c[j]*x) for j in range(3)))**2
            energy+=2*pi*simpson([integrand(l+(r-l)*k/N) for k in range(N+1)],(r-l)/N)
        assert norm < B/pi*energy + 2.e-8
        # Evaluate the one-dimensional kernel on both boundary sides.
        for t in [c[0]-h-.5,c[2]+h+1.3,*c]:
            vals=[psi(j,t) for j in range(3)]
            assert abs(sum(x*y for x,y in zip(vals,z)))**2/energy<=B/pi*sum(x*x for x in vals)+1.e-8
            n_gram+=1
print('Independent notched span:',n_gram,'evaluation bounds from time-domain convolution Grams, including B=1/2 and nonorthogonal translates.')

# Finite step spectra with exactly one/two-fold overlaps in a period.
# Direct (complex) Fourier-series energy vs the pointwise alias majorant.
n_alias=0
for j in range(10,21):
    B=F(j,20)
    for shift in [F(0),F(1,7),F(1,3)]:
        moments=[(F(-1,2)+F(k,8),complex((-1)**k,k-3)) for k in range(8)]
        breaks=sorted({F(0),B,*( (p-shift)%B for p,_ in moments ),(F(1,2)-shift)%B})
        value=F(0);budget=F(0)
        for l,r in zip(breaks,breaks[1:]):
            m=shift+(l+r)/2
            vals=[v for k in range(-3,4) for p,v in moments if p<=m+k*B<p+F(1,8)]
            assert len(vals)<=2
            val=sum(vals)
            value+=(r-l)*F(round(val.real**2+val.imag**2));budget+=(r-l)*sum(F(round(y.real**2+y.imag**2)) for y in vals)
        assert budget==sum(F(round(y.real**2+y.imag**2),8) for _,y in moments)
        assert value<=2*budget
        n_alias+=1
print('Independent alias boundary tests:',n_alias,'exact rational partition/periodizations including arbitrary translated origins.')
