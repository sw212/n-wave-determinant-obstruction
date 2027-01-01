#!/usr/bin/env python3
"""Finite deterministic checks only; synthetic nodes, not arithmetic zeros."""
from bisect import bisect_left, bisect_right
from fractions import Fraction as Q
import math
from random import Random

def phi(t,c):
    return c*t*(math.log(t)-1)

def shell(left,right,n,c,delta):
    d=Q(1,2**n)
    arr=[]
    for k in range(left*2**n,right*2**n):
        a=k*d
        m=math.floor(phi(float(a+d),c))-math.floor(phi(float(a),c))
        assert m>=0
        arr.extend(a+delta*j/(m+1) for j in range(1,m+1))
    return arr

def sinc_lattice(x,step):
    v=x/step
    if isinstance(v,Q) and v.denominator==1:
        return int(v==0)
    z=math.pi*float(v)
    return math.sin(z)/z if z else 1.0

def kernel(t,step):  # normalized cardinal zeros; U=sinc(t)^4 for finite diagnostics only
    def u(x):
        xf=float(x)
        return (math.sin(xf)/xf)**4 if xf else 1.0
    return sum(u(t-sh)*sinc_lattice(t-sh,step) for sh in (1,-1))

def old_poly(t,old):
    return math.prod((t*t-s*s)/(1-s*s) for s in old)

def main():
    c=12.5
    radii=[4,11,26,45,73,109]
    nodes=[Q(1)]
    for n,(lo,hi) in enumerate(zip(radii,radii[1:]),1):
        layer=shell(lo,hi,n,c,Q(1,2**(n+5)))
        assert len(layer)==math.floor(phi(hi,c))-math.floor(phi(lo,c))
        nodes.extend(layer)
    assert len(set(nodes))==len(nodes) and list(sorted(nodes))==nodes
    prng=Random(1701)
    probes=set(nodes[1:])|{Q(x) for x in radii}|{Q(prng.randrange(4000,109001),1000) for _ in range(4000)}
    for t in probes:
        j=min(bisect_right(radii,t)-1,len(radii)-2)
        d=2**(-1-j)
        n=bisect_right(nodes,t)
        assert abs(n-(1+phi(float(t),c)-math.floor(phi(4,c))))<=2+c*d*math.log(float(t+1))
    full=sorted(nodes+[-x for x in nodes])
    mixed=0
    for radius in radii[1:-1]:
        for h in (Q(1,4),Q(1),Q(3,2)):
            for cut in (Q(1,5),Q(1,2),Q(4,5)):
                l=radius-h*cut;r=l+h
                count=bisect_right(full,r)-bisect_left(full,l)
                rev=bisect_right(full,-l)-bisect_left(full,-r)
                assert count==rev
                # Both endpoint bounds imply this coarse discrepancy budget.
                assert abs(count-(phi(float(r),c)-phi(float(l),c)))<=5+2*c*math.log(float(r+1))
                mixed+=1
    old=[Q(13,3),Q(47,9),Q(101,17)]
    latticechecks=0
    for d in (Q(1,2),Q(1,4),Q(1,8),Q(1,16)):
        for t in [-x for x in old]+old:
            assert old_poly(t,old)==0
        for sign in (-1,1):
            t=Q(sign)
            assert old_poly(t,old)*kernel(t,d)==1
        for k in range(-400,401):
            t=k*d
            if abs(t)!=1:
                assert kernel(t,d)==0
                latticechecks+=1
    d=Q(1,4)
    def energy(delta):
        return sum((float(old_poly(x,old))*kernel(x,d))**2 for x in shell(8,12,2,2.1,delta))
    e1=energy(Q(1,2**12)); e2=energy(Q(1,2**16))
    ratio=e1/e2
    assert 252 < ratio < 260
    print(f"PASS: {len(nodes)} distinct positive nodes; {len(probes)} cumulative-count probes; {mixed} reflected mesh-transition windows.")
    print(f"PASS: {latticechecks} cardinal off-target lattice zeros; 24 old-node zeros; 8 exactly normalized targets.")
    print(f"PASS: 16-fold cluster-width reduction, off-target energy ratio {ratio:.6f} (quadratic limit 256).")
    print("Finite synthetic diagnostics only; no arithmetic ordinates, numerical decay-rate claim, or infinite-tail certification.")
if __name__=="__main__":
    main()
