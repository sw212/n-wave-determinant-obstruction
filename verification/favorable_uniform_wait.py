from math import log,log1p,exp
from fractions import Fraction as Q
n=0
for r in range(90):
 v=r+1
 for t in range(0,701,7):
  assert 1-Q(2*r,4*v+t)>=Q(1,2); n+=1
print(n,'exact normalized logarithmic-derivative lower bounds.')
n=0
for r in range(80):
 v=r+1
 for frac in (1,1.5,2,5,17,100):
  D=8*v*frac
  logW=D-2*r*log1p(D/(4*v))
  old=D-16*v+2*r*log(2*v/D)
  assert logW<=old+16*v+2*r*log(2)+1e-8
  for j in range(20):
   z=D*j/19
   assert z-2*r*log1p(z/(4*v))<=logW-(D-z)/2+1e-9;n+=1
print(n,'uniform budget and exponential cell comparisons.')
# Directly check the comparison at the proposed boundary, all orders, independently
# of any unknown optimum. Test point is beyond a bound obtained with explicit B.
n=0
for H in (3,8,30,300,700):
 x=exp(H)
 for r in (0,1,2,8,10,30,300,3000,100000,10**12):
  v=r+1; b=22
  # Coarse y<=4(H+bv); log(1+y/(4v))<=log(1+H/v)+log(1+b)
  # 2log(1+y/x)<=8 H/x+8b v/x<= (3+ b)v for x>=8
  c=2*log1p(b)+3+2*b
  y=H+2*r*log1p(H/v)+c*v
  assert y-(H+2*r*log1p(y/(4*v))+v*b+2*log1p(y/x))>0
  n+=1
print(n,'all-order exterior boundary comparisons; no actual atom locations simulated.')

# Independent test: interval colors and strict-future indexing, including starts
# which equal an occupied frequency (bisect_right, never bisect_left).
from bisect import bisect_right
from itertools import accumulate
from math import isclose
s=list(accumulate([3]+[1+(i*i+5*i)%13 for i in range(150)]))
nn=0; tests=0
for v in range(1,46):
    right=[None]*v
    for i in range(len(s)-v):
        x0,x1,terminal=s[i],s[i+1],s[i+v]
        k=i%v
        assert right[k] is None or right[k]<=x0
        right[k]=terminal;nn+=1
        # Direct half-open cell samples and an upper Riemann bound at each
        # sample (the common T is essential).
        r=v-1
        for j in range(12):
            x=Q(x0)+Q(j,12)*(x1-x0)
            y=terminal-x
            assert s[bisect_right(s,x)+v-1]==terminal and x+y==terminal
            assert bisect_right(s,x+y)-bisect_right(s,x)==v
            d=x-x0;rho=float((4*v+terminal-x0)/(4*v+y))
            assert 2*r*log(rho)<=float(d)/2 + 1e-12
            tests+=1
print(nn,'same-color disjoint spans;',tests,'strict-future cell and independent transfer checks.')
# For values of b,v,x we independently solve the pre-bootstrap implicit
# inequality by bisection at its increasing zero, rather than testing only
# the proposed explicit upper bound. All variables are dimensionless.
n=0
for b in (1,4,18,100):
 for x in (8,21,1e3,1e8,1e50):
  H=log(x)
  for r in (0,1,5,40,1000,1000000,10**24):
   v=r+1
   def resid(y): return y-H-b*v-2*r*log1p(y/(4*v))-2*log1p(y/x)
   lo=0.;hi=8*(H+b*v)
   assert resid(lo)<0<resid(hi)
   for _ in range(90):
    mid=(lo+hi)/2
    if resid(mid)>0: hi=mid
    else: lo=mid
   c=2*log1p(b)+3+2*b
   assert hi <= (H+2*r*log1p(H/v)+c*v)*(1+1e-12)
   n+=1
print(n,'independent monotone implicit inversions across small through super-height orders.')
