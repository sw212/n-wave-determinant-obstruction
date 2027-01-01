"""Finite exact diagnostics; they do not prove compactness or uniformity."""
from fractions import Fraction as F
from itertools import product
def ov(l,r,a,b,d):
    return max(0,min(r,b-d)-max(l,a-d))
c=q=0
for d in [F(4,5),F(5,6),F(6,7),F(7,8),F(8,9)]:
    for m in range(32,112):
        s=(1-d)/m
        # A step-density analogue of the central smooth unit-mass correction.
        x=[(-d/2-s,-d/2+s,F(1)),(d/2-s,d/2+s,F(1)),(-d/8,d/8,-16*s/d)]
        assert all(F(-1,2)<=l<r<=F(1,2) for l,r,_ in x)
        assert sum((r-l)*v for l,r,v in x)==sum((r*r-l*l)*v/2 for l,r,v in x)==0
        assert sum((r-l)*v*v for l,r,v in x)==4*s+64*s*s/d
        assert sum(ov(l,r,a,b,d)*v*w for l,r,v in x for a,b,w in x)==2*s
        c+=1
for row in product((-1,0,1), repeat=7):
    for j in (4,5,6):
        lhs=sum(v*v for v in row)-2*sum(v*w for v,w in zip(row,row[j:]))
        rhs=sum((v-w)**2 for v,w in zip(row,row[j:]))+sum(v*v for v in row[len(row)-j:j])
        assert lhs==rhs>=0
        q+=1
print(c,'rational endpoint-sliver pair calibrations;',q,'exact signed disjoint-slice square identities.')
