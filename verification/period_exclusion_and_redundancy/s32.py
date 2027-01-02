"""Individually nonredundant periods. Run beside audit.py and s31polys.txt."""
from audit import *
mt=Q('.15737789554151');mm=Q('.15737789554043');c=1-mt
lam=Q('.14279053238086');G=Q('.04');radius=Q('.000018')
bd=3+3*(2*(1-lam)+lam*(2*h*h+2*s*s)/(s-h))
zupper=Q('2.522e-10');assert zupper*zupper>Q('6.356e-20')
assert G*radius>zupper and G*radius**2-2*zupper*radius>bd*(mt-mm)
P=Trial([Q(0),1-s,s-h,h,h+1-s,s,Q(1)],rows('s31polys.txt'))
jh=P.fold(h)
def low(j):
 return (1-j)*(P.C-mt*(3-P.n))+mt*j*(P.n-P.fold(j))
def high(j):
 return (j-h)*(P.C+P.n-3*mt)-h*(j-c)*jh-j*(c-h)*P.fold(j)
def verify(a,b,mode):
 cuts=sorted({a,b}|{v-u for u in P.E for v in P.E if a<v-u<b})
 for l,t in zip(cuts,cuts[1:]):
  func=low if mode=='low' else high
  B=bern(func,l,t);lb=min(B)
  # Require the interval-wide Lipschitz perturbation to fit the signed margin.
  if mode=='low':
   assert t<=c
   den=1-l;L=3*(1+mt*(1+t+t*t/(1-t)))
  else:
   assert l>=c
   den=t-h;L=6
  # The minimum of the *cleared* residual is divided by the largest
  # denominator, which is positive on the whole interval.
  gap=lb/den-L*radius
  assert gap>0,(l,t,gap)
  x=Q(5,23)
  assert sum(v*comb(17,k)*x**k*(1-x)**(17-k) for k,v in enumerate(B))==func(l+(t-l)*x)
  print(mode,str(l),str(t),'Bernstein lower / denominator, L times radius, remaining exclusion',float(lb/den),float(L*radius),float(gap))
verify(Q('.730'),c,'low');verify(c,Q('.9194'),'high');verify(Q('.921'),Q('.999'),'high')
print('fixed target; individual floor; radius bound',float(c),float(2/c),float(radius))
