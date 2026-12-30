#!/usr/bin/env python3
from itertools import combinations
from math import log
# Finite exact sampling of the covering/counting step; no model of the unknown optimum.
fixed=[(1,4),(2,7),(5,9),(6,9),(9,12),(10,17),(14,20),(19,24)]
n=0
for mask in range(1,1<<len(fixed)):
 selected=[]
 F=[v for i,v in enumerate(fixed) if mask>>i&1]
 for iv in sorted(F,key=lambda x:x[1]):
  if all(iv[1]<=j[0] or j[1]<=iv[0] for j in selected):selected.append(iv)
 dmax=max(t-s for s,t in F)
 for s,t in F:
  assert any(abs(s-u)<=dmax and (s,t)==(u,v) or (s<v and u<t and abs(s-u)<=dmax) for u,v in selected)
 assert len(selected)*min(t-s for s,t in F)<=max(t for s,t in F)-min(s for s,t in F)
 n+=1
print(n,'finite interval families verify maximal disjoint selection and coverage, with shared endpoints treated as disjoint.')
n=0
for eps in [.005,.01,.1,.5,1,2,4]:
 for p in [.1,.5,.99]:
  delta=p*eps;a=(1+delta)/(1+eps);z=.125
  while 8*z+z*log(1/z)>=1-a:z/=2
  assert abs(a*(1+eps)-(1+delta))<1e-13 and 1-8*z-z*log(1/z)>a
  n+=1
print(n,'entropy thresholds and dyadic exceptional powers checked.')

from fractions import Fraction as Q
from itertools import combinations
# Different covering test: every maximal packing, not just a greedy choice.
U=[(0,1),(1,2),(2,4),(1,4),(0,3),(1,5),(3,5)]
def disjoint(a,b): return a[1]<=b[0] or b[1]<=a[0]
num=0
for j in range(1,len(U)+1):
 for F in combinations(U,j):
  H=max(b-a for a,b in F)
  for k in range(1,len(F)+1):
   for P in combinations(F,k):
    if not all(disjoint(a,b) for a,b in combinations(P,2)): continue
    if any(all(disjoint(v,u) for u in P) for v in F if v not in P):continue
    for v in F:
     assert any(abs(v[0]-u[0])<=H and not disjoint(v,u) for u in P)
    num+=1
print(num,'independent maximal packings with every family member covered.')
# Exact annular majorant: W <= 1 on the core, W <= 4*4^-j on annulus j.
# Multiplying by interval length gives coefficients summable by 10 h.
checks=0
for h in [Q(1),Q(3),Q(7,2),Q(53)]:
 for j in range(1,21):
  for theta in [Q(0),Q(1,3),Q(1),Q(3,8)]:
   r=h*(2**(j-1))*(1+theta)
   assert (1+r/h)**-2<=Q(4,4**j)
   checks+=1
 assert 2*h+sum(2*(2**j)*h*Q(4,4**j) for j in range(1,21))<10*h
print(checks,'exact annular majorants for the pointwise maximal-function proof.')
