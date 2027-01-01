#!/usr/bin/env python3
"""Finite deterministic checks. They do not sample or certify the infinite zero set."""
from fractions import Fraction as Q
from itertools import combinations
from math import ceil, floor, log, exp, pi, e, sin, cos, isclose
from random import Random

def cells_for(lo, hi, d, h):
    # Derive via center distance, independent of the endpoint counting formula.
    mid = (lo + hi) / 2
    j0 = floor((mid-d)/h)
    n = ceil((hi-lo)/(2*h)) + 3
    return {j for j in range(j0-n, j0+n+1)
            if abs(d+(Q(j)+Q(1,2))*h-mid) <= (hi-lo+h)/2}

cases = covers = factors = capped = touch = 0
for h in (Q(1,4), Q(2,7), Q(3,5)):
    for core in (3*h,Q(7,4)*h):
        bag = [-400*h,-h,0,h/2,2*h,19*h/3,505*h]
        for D in combinations(bag,3):
            for d in D:
                union = set()
                for lo,hi in [(-core,core)]+[(u-h/2,u+h/2) for u in D]:
                    jj = cells_for(lo,hi,d,h)
                    assert len(jj) <= floor((hi-lo)/h)+2
                    touch += len(jj) == floor((hi-lo)/h)+2
                    union |= jj
                    for p in range(13):
                        x = lo+(hi-lo)*p/12
                        assert any(abs(d+(Q(j)+Q(1,2))*h-x) <= h/2 for j in jj)
                        covers+=1
                n=len(union)
                assert n<=floor(2*core/h)+2+3*len(D)
                dis=sorted(abs((Q(j)+Q(1,2))*h) for j in union)
                logprod=0.
                for i,t in enumerate(dis,1):
                    assert t>=i*h/4
                    bt=.25/n
                    slope=min(bt,pi/(2*float(t)))
                    capped += slope<bt
                    fac=sin(slope*float(t))
                    assert fac+1e-14>=float(.25*h*i/(2*pi*n))
                    logprod+=log(fac)
                    factors+=1
                assert logprod>=n*log(float(.25*h)/(2*pi*e))-1e-13
                cases+=1

weight = arithmetic = 0
for t in [0,-19.2,438.5,2.e7,-2.e11,8.e14]:
    for u in [0,.001,-1.,2.,4.,-7.5,11.,113.,2.e4,-3.e18]:
        d=t+u
        y=u/4
        Qd=sin(y)/y if y else 1
        assert log(e+abs(d))*Qd**2<=(1+log(5))*log(e+abs(t))+1e-13
        weight+=1
for B in range(4,110):
    s=B+2
    # Positive integral divided by 2 pi^3, scaled by s^2:
    positive=Q(s**3,4)*(Q(1,(s-1)**2)-Q(1,s**2))
    assert Q(1,2)<positive<=Q(2,3)
    h=pi/(s-1)
    angle=(B+.5)*h/2
    assert isclose(pi/2-angle,pi/(4*(s-1)),abs_tol=1e-13)
    assert 1/cos(angle)<=2*(s-1)
    arithmetic+=1

tailcases=0
for B in (4,7,30):
    for T in (8,13,35):
        k=B*T//4
        assert k>=B*T/8
        # The analytic geometric shell majorant after extracting T*4^{-k}.
        ratio=Q(1,2**(2*k-1))
        assert 1/(1-ratio)<=2 and ratio/(1-ratio)**2<=2
        for j in range(11):
            for p in (Q(1),Q(4,3),Q(3,2),Q(29,16)):
                distance=T*2**j*p
                assert Q(2*k, B*distance)<=Q(T,2*distance)
                assert Q(T,distance)**(2*k)<=Q(1,2**(2*k*j))
                tailcases+=1
# Exact shell envelope on a separate synthetic integer spectrum (weights grow);
# the construction argument itself uses the zeta zero count on the actual spectrum.
synthetic=0
for B in (4,5,9):
    for T in (9,12,23):
        k=B*T//4
        d=21
        for side in (-1,1):
            ee=major=0.
            for u in range(T,2001):
                t=d+side*u; mass=1+int(log(e+abs(t)))
                y=B*u/(2*k)
                ee+=mass*(sin(y)/y)**(2*k)
                major+=mass*(.5*T/u)**(2*k)
                synthetic+=1
            assert ee<=major*(1+1e-11)
print(f"PASS {cases} independent exact grids; {covers} net probes; {touch} extremal cell counts.")
print(f"PASS {factors} ordered sine factors including {capped} individually capped remote factors.")
print(f"PASS {weight} logarithmic weight/sinc pairs; {arithmetic} positive integral and cosine-margin checks.")
print(f"PASS {tailcases} exact dyadic tail probes; {synthetic} weighted synthetic samples for converse.")
print("Finite checks only: no numerical assertion about RH, a simple-only subsequence, or sharp bandwidth.")
