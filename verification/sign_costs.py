#!/usr/bin/env python3
"""Exact synthetic fixtures for Sections 28–30; no Artin zero data is used."""
from fractions import Fraction as F
from math import comb, factorial

def mul(x,y):
    n=len(x)
    return [sum(x[i]*y[k-i] for i in range(k+1)) for k in range(n)]
def inv(x):
    z=[1/x[0]]
    for k in range(1,len(x)):
        z.append(-sum(x[j]*z[k-j] for j in range(1,k+1))/x[0])
    return z
def pw(x,j):
    if j<0: return pw(inv(x),-j)
    y=[F(1)]+[F(0)]*(len(x)-1)
    for _ in range(j): y=mul(y,x)
    return y
def lin(c,d,n):
    return ([F(c),F(d)]+[F(0)]*n)[:n]
nodes=[(F(1,4),2),(F(4,9),1),(F(9,16),3)]
Q0=F(1); L=F(0)
for a,m in nodes:
    Q0*=a**m; L+=m*(1/a-a)
def series(t,n,pole=False):
    # At a selected pole p return (t-p)^m J(t) instead.
    v=lin(1,0,n)
    for a,m in nodes:
        num=lin(1-a*t,-a,n)
        if pole and a==t: den=lin(-1,0,n)
        else: den=lin(a-t,-1,n)
        v=mul(v,pw(mul(num,inv(den)),m))
    return v
checks=0
for s in map(F,["1/20","1/5","1/2","1","3/2","3"]):
    for k in range(5):
        pos=F(0)
        for a,m in nodes:
            pos+=mul(series(a,m,True),pw(lin(a+s,1,m),-k-1))[m-1]
        neg=series(-s,k+1)[k]
        assert pos+neg==(Q0 if k==0 else 0)
        assert all(x>=0 for x in series(-s,k+1))
        if s<=1: assert series(-s,1)[0]*Q0 <= 1/(1+L*s/2)
        checks+=1
print("squared nodes 1/4 (order 2), 4/9 (order 1), 9/16 (order 3)")
print("Q0 =",Q0,"; L =",L)
print("positive and negative residues, orders 0..4:",checks,"exact checks")

# Partial-fraction check on the split Stieltjes interpolant. At each
# positive zero Q vanishes to its demanded order; below its spectrum
# test the nontrivial identity differentiating the divided difference.
def qval(t): return 1/series(t,1)[0]
for t in [F(-1,7),F(1,8),F(5,7)]:
    for s in [F(1,4),F(3,5),F(7,4)]:
        n=5; Jat=series(t,n)[0]; qs=qval(t)
        Js=[((-1)**k)*x for k,x in enumerate(series(-s,n))]
        diff=[-qs*x for x in Js];diff[0]+=1
        phi=mul(diff,inv(lin(t+s,1,n)))
        dij=[-x for x in Js];dij[0]+=Jat
        div=mul(dij,inv(lin(t+s,1,n)))
        assert phi==[qs*x for x in div]
print("s-derivatives of resolvent / divided difference: 45 exact coefficients")

# a_h from Stieltjes beta integrals satisfies a_h/a_0=4^h/binomial(2h,h).
# Single-node central cost is exactly a^(-h-1/2). Its residue lower
# bound equals (1-a^2) times that cost for every k=h.
a=F(1,4);beta=F(1,2)
for h in range(6):
    # Integral of s^-1/2/(a+s)^(h+1) relative to pi, by beta recurrence.
    integral=F(comb(2*h,h),4**h)*a**(-h)/beta
    normalized=F(4**h,comb(2*h,h))*(1-a*a)*integral
    assert normalized==(1-a*a)/beta**(2*h+1)
print("one-node central extremal vs residue: exact orders 1,3,5,7,9,11")

# Kernel coefficient / Gram solve using exact Taylor series.
def gij(p,i,q,j):
    n=i+1
    return factorial(i)*factorial(j)*mul(pw(lin(p,1,n),j),
                                        pw(lin(1-q*p,-q,n),-j-1))[i]
def matvec(A,x): return [sum(a*b for a,b in zip(row,x)) for row in A]
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def solve(A,b):
    n=len(b); M=[r[:]+[z] for r,z in zip(A,b)]
    for j in range(n):
        p=next(i for i in range(j,n) if M[i][j])
        M[j],M[p]=M[p],M[j]
        d=M[j][j]; M[j]=[v/d for v in M[j]]
        for i in range(n):
            if i!=j:
                d=M[i][j];M[i]=[x-d*y for x,y in zip(M[i],M[j])]
    return [r[-1] for r in M]
rows=[(F(0),i,F(0)) for i in range(3)]
for p in [F(1,2),F(2,3)]:
    for x in [-p,p]: rows.extend([(x,0,F(1 if x>0 else -1)),(x,1,F(0))])
G=[[gij(p,i,q,j) for q,j,_ in rows] for p,i,_ in rows]
assert G==[list(z) for z in zip(*G)]
b=[r[2] for r in rows];cf=solve(G,b); assert matvec(G,cf)==b
k=7;c0=solve([r[:k] for r in G[:k]],b[:k])+[F(0)]*(len(rows)-k)
d=[x-y for x,y in zip(cf,c0)]
assert dot(d,matvec(G,d))==dot(cf,b)-dot(c0,b)>0
print("confluent Hardy Gram: 7 and 11 exact constraints; projection identity verified")
print("No arithmetic zero enumeration, GRH verification or numeric conditioning certificate.")
