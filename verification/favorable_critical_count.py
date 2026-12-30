#!/usr/bin/env python3
from math import exp, log, log1p, pi
n=0
# For fixed relative surplus, w and eps, check the exact entropy maximum bound
# on a dimensionless scale. This is not sampling an optimal spectrum.
for w in (2,4,8,12,20,32,60):
 for e in (.1,.3,.7):
  for d in (83.0,720.0,1893.0):
   U=d*w; H=U*exp(w); a=(H+U)/2
   V=(1-e/2)*U/(2*w)
   assert abs(log(a/V)-(w+log(w)-log(1-e/2)+log1p(exp(-w))))<1e-12
   for k in (0,1,int(V/4),int(V/2),int(V)-1):
    if k<0 or k+1>V: continue
    loss=16*(k+1)+2*k*log(a/(k+1))
    assert loss<=2*V*(8+log(a/V))+1e-8
    n+=1
print(n,'normalized entropy comparisons and surplus identities.')
n=0
for j in (550,750,950,1200,2400,5000):
 H=j*log(2);P=2*H
 q=round(P/(2*pi))
 for r in (0,1,2,3,7):
  for bj in (log1p(log1p(H)),H/4):
   G=H+log(2)+2*r*log(H+log(2))-bj+2
   short=(P-G)/(q-r-1)
   gaps=[G/(r+1)]*(r+1)+[short]*(q-r-1)
   assert .5<short<7 and abs(sum(gaps)-P)<1e-8
   for k in (0,1,2,4,8,12):
    for i in range(-k,r+1):
     seq=[gaps[(i+a)%q] for a in range(k+1)]
     h=sum(seq);s=sum((i+a)%q<=r for a in range(k+1))
     assert s<=r+1
     if s==r+1:
      assert k>=r and G-1e-8<=h<=G+7*k+1e-8
     else:
      assert h<=r*G/(r+1)+7*(k+1)+1e-8
     n+=1
print(n,'clustered-span comparisons including crossing periods, both cost regimes and r=0.')
print('No actual occupied frequencies evaluated. Asymptotic rate and synthetic method barrier are analytic.')
from fractions import Fraction as Q
# Two neighbouring blocks may switch policy; a long cluster is aligned with the left boundary.
n=0
for r in range(6):
 for policies in ((0,1),(1,0),(1,1)):
  loc=[Q(0)]; mark=[]
  for block,active in enumerate(policies):
   for period in range(3):
    q=40+block; G=Q(90+5*block); P=Q(200+7*block)
    first=loc[-1]
    gaps=([G/(r+1)]*(r+1)+[(P-G)/(q-r-1)]*(q-r-1)) if active else [P/q]*q
    for j,g in enumerate(gaps):
     mark.append((block,period) if active and j<=r else None); loc.append(loc[-1]+g)
    if active:
     for a in (Q(0),Q(1,3),Q(1)):
      x=first+a; y=first+G
      assert sum(x<s<y for s in loc)==r
      assert sum(x<s<=y for s in loc)==r+1
  for k in range(12):
   for j in range(len(mark)-k):
    touched=set(mark[j:j+k+1])-{None}
    assert len(touched)<=1
    n+=1
print(n,'independent exact cross-block span checks with strict endpoint count audit.')
# Close the compensated entropy estimate with explicit sufficient regime,
# using symbols through log(H/u) rather than instantiating very large H.
for eps in (.02,.1,.25,.5):
 for w in (2**15,2**18,2**20):
  assert (1-eps/2)*(1+(8+log(w)-log(1-eps/2)+log1p(exp(-w)))/w)<1-eps/4
print('12 compensated loss comparisons at a strict asymptotic margin.')
