#!/usr/bin/env python3
"""Finite checks for §§48–52. Only the written arguments establish the theorems."""
from cmath import exp as complex_exp
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod

getcontext().prec = 140
ONE = D(1)
def dec(x):
    return D(x.numerator) / D(x.denominator) if isinstance(x, F) else D(x)

def atan_inverse(q):
    x = ONE / q
    total = term = x
    for n in range(1, 150):
        term *= -x*x
        new = total + term/(2*n+1)
        if new == total:
            break
        total = new
    return total

PI = 16*atan_inverse(5) - 4*atan_inverse(239)
def trig(x, sine=False):
    x = x % (2*PI)
    if x > PI:
        x -= 2*PI
    parity = int(sine)
    term = x if sine else ONE
    y = term
    for n in range(2+parity, 300, 2):
        term *= -x*x / (n*(n-1))
        new = y + term
        if new == y:
            break
        y = new
    return y

def hyperbolic(x, odd=False):
    return (x.exp() + (-x).exp()*(-1 if odd else 1))/2

def cosine(g,s):
    return trig(g*s) if g else hyperbolic(s/2)

def bary(t):
    return [F((-1)**(len(t)-1), prod(u-v for k,v in enumerate(t) if k!=i))
            for i,u in enumerate(t)]

def determinant(a):
    a = [list(map(F,row)) for row in a]
    v = F(1)
    for j in range(len(a)):
        p = next((k for k in range(j,len(a)) if a[k][j]), None)
        if p is None:
            return F(0)
        if p != j:
            v = -v
            a[p],a[j] = a[j],a[p]
        pivot = a[j][j]
        v *= pivot
        for k in range(j+1,len(a)):
            ratio = a[k][j]/pivot
            a[k] = [u-ratio*w for u,w in zip(a[k],a[j])]
    return v

counts = dict(moment=0, probes=0, interp=0, slopes=0, ode=0, wronskian=0, spline=0)
# These finite test frequencies are illustrative, not approximations to zeta zeros.
glist = [0,2,32,512,8192,131072]
grid0 = [D(10)**(-7+D(j)/24) for j in range(217)]
for m in range(1,6):
    gs = glist[:m+1]
    t = [F(-1,4)]+[F(g*g) for g in gs[1:]]
    bs = bary(t)
    for j in range(m+1):
        assert sum(c*u**j for c,u in zip(bs,t)) == ((-1)**m if j==m else 0)
        counts['moment'] += 1
    assert sum(c/g for c,g in zip(bs[1:],gs[1:])) != 0
    grid = grid0 + [D(j)/(gs[-1]*7) for j in range(1,301)]
    for s in grid:
        assert sum(dec(c)*cosine(g,s) for c,g in zip(bs,gs)) > 0
        counts['probes'] += 1
    if m>1:
        for s in map(D,('.01','.27','1.8')):
            J = sum(cosine(gs[j],s)*prod(dec((t[-1]-t[k])/(t[j]-t[k]))
                        for k in range(m) if k!=j) for j in range(m))
            val = ((-1)**m*(cosine(gs[-1],s)-J)
                   /prod(dec(t[-1]-t[k]) for k in range(m)))
            direct = sum(dec(c)*cosine(g,s) for c,g in zip(bs,gs))
            assert abs(val-direct) < D('1e-118')
            counts['interp'] += 1
    # Full exponential jet at the origin, using a real sine/cosine basis.
    J=[]
    for j in range(2*m+2):
        row=[F(1,2)**j,F(-1,2)**j]
        for g in gs[1:]:
            row.extend((0 if j%2 else (-1)**(j//2)*g**j,
                        (-1)**(j//2)*g**j if j%2 else 0))
        J.append(row)
    assert determinant(J)
    counts['wronskian'] += 1

for g,s in product(map(D,('.8','2','13','19')),map(D,('.3','1.7','2.9'))):
    slope = ((trig(g*s,True)-2*g*hyperbolic(s/2,True))
             /(hyperbolic(s/2)-trig(g*s)))
    w=D('1e-18')
    y=-w*hyperbolic(s/2,True)/(1-w)
    v=2*(y+(1+y*y).sqrt()).ln()
    mu=(1-w)*hyperbolic(v/2)+w*hyperbolic(s/2)
    re=((1-w)*trig(g*v)+w*trig(g*s))/mu
    im=((1-w)*trig(g*v,True)+w*trig(g*s,True))/mu
    scale=w*w
    fac=trig(g*scale,True)/(g*scale)/(hyperbolic(scale/2,True)/(scale/2))
    assert abs(im*fac/(1-re*fac)-slope) < D('1e-12')*(1+abs(slope))
    counts['slopes'] += 1

for a,h,tau in product(((1,2,6),(5,1,3),(2,8,-1),(9,-1,7)),
                       (-.3,.2,.95),(-.9,.27)):
    M=[[h*complex_exp(1j*(u-v)*h*tau) if i!=j else 0
        for j,v in enumerate(a)] for i,u in enumerate(a)]
    for i,j in product(range(3),repeat=2):
        sq=sum(M[i][k]*M[k][j] for k in range(3))
        assert abs(sq - h*M[i][j] - (2*h*h if i==j else 0))<2e-14
        assert abs((a[i]-a[j])*(sq-h*M[i][j]))<1e-13
    counts['ode'] += 1

# Coarse externally certified zeta brackets; no zeta zeros are computed here.
glo,ghi,hlo,hhi=map(F,(14,'14.2',21,'21.1'))
assert hlo/ghi>F(5,4) and hhi/glo<F(7,4)
assert (hhi*hhi+F(1,4))/(glo*glo+F(1,4))<3
x=F(22,7)/glo
assert x*x/2/(1-x*x/12)<F(3,100)
assert 2*F(3,100)<1

c=F(1,100000)
assert c*384<F(1,120)
def spline(s, order):
    k=5-order
    return sum((-1)**j*comb(6,j)*max(F(0),s+3-j)**k
               for j in range(7))/factorial(k)
for idx in range(-192,193):
    s=F(idx,64)
    f=spline(s,0)
    d=spline(s,4)
    if abs(s)>=2:
        v=3-abs(s)
        assert f==v**5/120 and d==v
    else:
        assert f>=F(1,120) and abs(d)<=384
    assert f+c*d>=0 and ((f+c*d)>0)==(abs(s)<3)
    counts['spline']+=1

print("Exact barycentric Taylor identities:",counts['moment'])
print("140-digit-context positivity probes (sampled, not a sign proof):",counts['probes'])
print("Independent Lagrange-form divided differences:",counts['interp'])
print("Nonzero exact finite moment Wronskians:",counts['wronskian'])
print("Balanced two-atom wedge slope checks:",counts['slopes'])
print("Synchronized three-width matrix trajectories:",counts['ode'])
print("First two zeta packets: exact coarse-bracket sign enclosure passed")
print("Four-nonreal-zero example: global rational middle-floor bound passed")
print("Exact spline and positivity spot checks:",counts['spline'])
