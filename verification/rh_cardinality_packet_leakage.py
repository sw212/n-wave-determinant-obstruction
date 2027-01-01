#!/usr/bin/env python3
"""Finite diagnostics, no network or optional dependencies; not a test of RH."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import sin, log, exp, sqrt, factorial, ceil, e, isclose
import cmath

def sinc(x):
    return sin(x)/x if x else 1.0

# Gram integral of the actual finite prime-power polynomial evaluated two ways.
def mangoldt(n):
    for p in range(2, n+1):
        if n%p == 0:
            while n%p == 0:
                n //= p
            return log(p) if n==1 else 0
    return 0
def prime_check():
    nc=off=0
    for Y in (7,11,19,32,49):
        a=log(Y)/2
        terms=[(log(n), mangoldt(n)*(1-log(n)/log(Y))/sqrt(n))
               for n in range(2,Y+1) if mangoldt(n)]
        norm=sum(b*b for _,b in terms)
        for T,length in product((-1.3e5,-11.25,0,9.5,8.2e4),(0.5,7,23.5)):
            g=length*norm
            for (p,b),(q,c) in combinations(terms,2):
                v=(p-q)*length/2
                z=length*sinc(v)*cmath.exp(1j*(p-q)*T)
                assert abs(z)<=2*Y+1e-8
                g+=2*b*c*z.real
                off+=1
            assert -1e-7<=g<=(length+2*Y**2)*norm+1e-6
            N=1024
            direct=sum(abs(sum(b*cmath.exp(1j*(T+((i+0.5)/N-.5)*length)*p)
                               for p,b in terms))**2 for i in range(N))*length/N
            assert abs(g-direct)<3e-4*(1+length*norm), (Y,T,length,g,direct)
            nc+=1
    print(f"PASS {nc} translated von Mangoldt polynomial Gram integrals vs direct quadrature; {off} off-diagonal integral bounds.")

# Positivity diagonal lower bound (squares of multiplicities, not multiplicities).
def diag_check():
    n=boundary=0
    for a in (1,1.3,2,4.1):
        for centre in (-1000.,0.,1300.5):
            L=4
            t=[centre-2,centre-1.8,centre-.9,centre-.55,centre+2]
            m=[2,2,1,7,4]
            for i in range(801):
                x=centre-3+6*i/800
                v=[u*sinc(a*(y-x))**2 for y,u in zip(t,m)]
                diag=sum(z*z for z in v)
                assert sum(v)**2+1e-10>=diag
                near=sum(u*u for y,u in zip(t,m) if abs(y-x)<=1/a)
                assert diag+1e-8>=sin(1)**4*near
                n+=1
            for y in (t[0],t[-1]):
                assert y-1/a>=centre-L/2-1 and y+1/a<=centre+L/2+1
                boundary+=1
    print(f"PASS {n} weighted sinc-square diagonal tests (overlapping neighborhoods); {boundary} endpoint collars.")

# Integer cost underlying the bad-window count: full multiplicity charged once
# per erased DISTINCT point, no use of statistical independence. Two points/cell.
def erase_check():
    n=0
    for masses in product((1,2,4),repeat=6):
        eta=min(sum(masses[j:j+2]) for j in (0,2,4))//2
        assert eta
        for mask in range(64):
            r=mask.bit_count()
            erased=sum(v for j,v in enumerate(masses) if mask>>j&1)
            bad=0
            for j in (0,2,4):
                survivor=sum(masses[k] for k in (j,j+1) if not mask>>k&1)
                bad+=survivor<eta
            assert (bad*eta)**2<=erased**2<=r*sum(v*v for v in masses)
            n+=1
    print(f"PASS {n} exhaustive distinct-erasure/multiplicity window-charging cases.")

# Exact polynomial interpolation moments and bound for nonuniform separated nodes,
# including extrapolation and evaluation at a node. Trigonometric remainder as
# an independent numeric check; its bound uses the real derivative.
def interpolate_check():
    layouts=moment=real_cases=0
    for nodes0 in combinations(range(-5,6),4):
        nodes=list(map(Q,nodes0))
        for x in (Q(-13,2),Q(1,3),Q(6),nodes[1]):
            n=len(nodes)
            L=max(max(abs(x-u) for u in nodes),nodes[-1]-nodes[0])
            sep=min(b-a for a,b in zip(nodes,nodes[1:]))
            coeff=[]
            for j,s in enumerate(nodes):
                w=Q(1)
                for k,v in enumerate(nodes):
                    if k!=j: w*= (x-v)/(s-v)
                coeff.append(w)
            assert sum(map(abs,coeff))<=(2*L/sep)**(n-1)/factorial(n-1)
            for k in range(n):
                assert sum(c*s**k for s,c in zip(nodes,coeff))==x**k
                moment+=1
            for freq in (0.25,1.5):
                pred=sum(float(c)*sin(freq*float(s)+.8) for s,c in zip(nodes,coeff))
                prod=1.
                for s in nodes: prod*=abs(float(x-s))
                assert abs(sin(freq*float(x)+.8)-pred)<=freq**n/factorial(n)*prod+4e-13
                real_cases+=1
            layouts+=1
    scale=0
    for sigma,L in product((5,7.3,18,53),(10,100,1000,1e5)):
        n=ceil(4*e*sigma*L)
        assert n<=200*sigma*L
        assert e*sigma*L/n<=.25+1e-12
        scale+=1
    print(f"PASS {layouts} separated interpolation configurations, {moment} exact moment identities, {real_cases} trigonometric remainders, {scale} scale/absorption checks.")

if __name__=="__main__":
    prime_check(); diag_check(); erase_check(); interpolate_check()
