"""Joint redundancy for an unchanged common charge. Run beside audit.py and s31polys.txt."""
from audit import *
mt=Q('.15737789554151');mm=Q('.15737789554043');ct=1-mt;cu=1-mm
lam=Q('.14279053238086');G=Q('.04');R=Q('.000018');zmax=Q('2.522e-10')
bd=3+3*(2*(1-lam)+lam*(2*h*h+2*s*s)/(s-h))
assert zmax**2>Q('6.356e-20') and G*R>zmax and G*R**2-2*zmax*R>bd*(mt-mm)
P=Trial([Q(0),1-s,s-h,h,h+1-s,s,Q(1)],rows('s31polys.txt'))
jh=P.fold(h); b=ct/h-1;H=ct*(3-jh)-3+P.n+P.C;assert b>0
def num(j):return j*(3-P.n-P.C-cu*(3-P.fold(j)))+(cu-j)*H/b
a=Q('.502');d=Q('.718');cuts=sorted({a,d}|{v-u for u in P.E for v in P.E if a<v-u<d})
for lo,hi in zip(cuts,cuts[1:]):
 v=bern(num,lo,hi);lb=min(v)/hi
 # Bounds before clearing the denominator; direct folds satisfy 0<=D_j<=2jI.
 K=3*(2+2*cu*hi+(cu/lo-1)*(2+ct*2*h)/b)
 assert lb-K*R>Q('.00012')
 x=Q(11,29)
 assert sum(t*comb(17,k)*x**k*(1-x)**(17-k) for k,t in enumerate(v))==num(lo+(hi-lo)*x)
 print('whole added interval',str(lo),str(hi),'trial slack lower / error / uniform remainder',float(lb),float(K*R),float(lb-K*R))
print('exact infimum equality V(L union [.502,.718]) = V(L), with unchanged charge')
