"""Regression examples only; neither supplies measured zeta data nor proves an infinite estimate.
Python 3, mpmath 1.3.0.  Run: python3 check.py
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import sin, log, pi, floor, comb, cosh
import mpmath as mp

# K_n is a probability; a Fourier-domain truncation of a nonnegative
# trigonometric function need not be. Test its multiplier as specified.
nc = 0
for r,T,factor in product((0.15,0.5,2.5),(40,96,250,1200),(1,1.1,1.9,2.7,7,19.1)):
    n=floor(r*T/2)
    y=r*T*factor/n
    assert abs(sin(y)/y)<=.5+1.e-14
    assert n*log(abs(sin(y)/y))<=-n*log(2)+1.e-12
    nc+=1
print("High-band exponential convolution estimates:",nc)

def quadrature_poly_jets(nodes, y):
    # Each coefficient is y evaluated on the polynomial L_i(X), so it
    # realizes prescribed moments at degrees 0,1,2,3,4 exactly.
    outs=[]
    for i,a in enumerate(nodes):
        p=[Q(1)]
        for j,b in enumerate(nodes):
            if i==j: continue
            v=[Q(0)]*(len(p)+1)
            for k,c in enumerate(p): v[k]-=c*b/(a-b); v[k+1]+=c/(a-b)
            p=v
        outs.append(sum(c*v for c,v in zip(p,y)))
    return outs
nj=0
for nodes in combinations(range(1,13),5):
    for k in (0,2,4):
        y=tuple(int(a==k) for a in range(5))
        w=quadrature_poly_jets(nodes,y)
        assert all(sum(c*x**j for c,x in zip(w,nodes))==y[j] for j in range(5))
        nj+=1
print("Exact five-node flat sine calibration rows:",nj)

# Near a NONZERO quadratic-phase contact for integer measured nodes.
# Use high precision because u is very large and its residue is tiny.
mp.mp.dps=70
f=mp.mpf
taylor=0
for h,k,delta,omega,rho,w,lam in product(
        (-4,-1,1,4),(125000,9000000),('-.002','.0003'),('-.013','.006'),
        ('.2','.8'),('.2','.6'),(1,2,4,7,11)):
    # law has weight w at ±R and (1-w) at ±rho*R in symmetric pairs
    rho,w,delta,omega=map(f,(rho,w,delta,omega))
    u=mp.sign(h)*2*mp.pi*k+delta; x0=4*mp.pi*h
    R=mp.sqrt((x0+omega)/(u*(w+(1-w)*rho**2)))
    m2=R**2*(w+(1-w)*rho**2); m4=R**4*(w+(1-w)*rho**4)
    hf=w*mp.cos(lam*R)+(1-w)*mp.cos(lam*rho*R)
    t=u*m4
    z=delta+u*(hf-1)+x0*lam**2/2 # subtract exact integer phase
    L=delta-omega*lam**2/2+t*lam**4/24
    zbound=abs(delta)+abs(omega)*lam**2/2+abs(t)*lam**4/24
    rb=abs(t)*R**2*lam**6/720
    tiny=f('1e-55')
    assert abs(z-L)<=rb+tiny and abs(z)<=zbound+tiny
    assert abs(hf*mp.cos(u*hf)-hf)<=zbound**2/2+tiny
    assert abs(hf*mp.sin(u*hf)-L)<=zbound**2+m2*lam**2*zbound/2+rb+tiny
    taylor+=1
print("Quartic moment contact remainders on nonzero windings:",taylor)

# Independent finite-kernel checks. Compare a direct midpoint quadrature
# in physical space with its trigonometric/cosh multipliers; a threefold
# smoothed finite test is not the same thing as clipping its coefficients.
from math import cos, sinh
from itertools import product as cartesian
nk=0
for r in (.09,.7):
    n=3
    q=14
    offsets=[r/n * ((2*j+1)/q-1) for j in range(q)]
    locations=[sum(zs) for zs in cartesian(offsets,repeat=n)]
    def average(fn):
        return sum(fn(z) for z in locations)/len(locations)
    for x,freq in cartesian((-.8,-.11,.48),(1.,3.,11.)):
        # Factorized midpoint transform is exact on this discrete product.
        dc=sum(cos(freq*z) for z in offsets)/q
        ch=sum(cosh(z/2) for z in offsets)/q
        direct=average(lambda z: cosh((x-z)/2)-cos(freq*(x-z)))
        fact=ch**n*cosh(x/2)-dc**n*cos(freq*x)
        assert direct>=0 and abs(direct-fact)<2e-13
        value=average(lambda z: sin(freq*(x-z)))
        assert abs(value-dc**n*sin(freq*x))<2e-13
        nk+=1
print("Direct physical-space convolution/multiplier comparisons:",nk)
