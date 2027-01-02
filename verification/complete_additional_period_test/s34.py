"""S34 candidate; uses the independent symbolic S32/S33 audit in public v0.1.89."""
from fractions import Fraction as Q
import direct as d
from audit import Trial,h,s,rows,lower,slacks
P=Trial([Q(0),1-s,s-h,h,h+1-s,s,Q(1)],rows('s31polys.txt'))
assert (P.C,P.n)==(d.C,d.n)
old=Q('.15737789554043');l=Q('.14279053238086')
d.mm=Q('.1573778955404710');d.mu=Q('.1573778955404720');d.u=1-d.mm;d.c=1-d.mu
g=Q('.039999999999');R=d.radius=Q('.00000022')
for m in [d.mm,d.mu]:
 assert g<Q('.04')-d.M1*abs(m-old)
t=lower(P,d.mm,l,{h:Q(1)},g)
assert t[2]>Q('2.16e-16')
Y,Z,K=lower(P,d.mu,l,{h:Q(1)},g);zz=Q('2.522e-10')
assert Y>Q('-1.689e-15') and Z<zz*zz and g*R>zz and g*R**2-2*zz*R+Y>0
true_slacks=slacks(P,d.c,[Q(1),h,s]);assert min(true_slacks)>Q('3.55e-16')
assert 2/d.u>Q('2.3735432401014821') and 2/d.c<Q('2.3735432401014850')
print('base exclusion surplus; upper-probe Y, Z^2, min true slack; radius',
      *map(float,[t[2],Y,Z,min(true_slacks),R]))
groups=[('redundant',['.500013','.501','.580','.700','.720','.7213','.721348'],'6.67e-8'),
        ('below',['.721376','.7215','.73','.84',str(d.c)],'6.82e-8'),
        ('above',[str(d.c),'.919','.9199959'],'6.38e-9'),
        ('above',['.9200092','.921','.999','.9999922'],'6.38e-9')]
count=0
for mode,cuts,limit in groups:
 for a,b in zip(cuts,cuts[1:]):
  lo,err,v=d.verify(Q(a),Q(b),mode);assert v>Q(limit);count+=1
  print(mode,a,b,'certified remainder (display)',float(v))
assert count==15
print('270 degree-17 Bernstein controls on 15 closed intervals; no arithmetic change.')
