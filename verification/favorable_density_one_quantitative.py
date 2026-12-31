# Exact rational interpolation identities, including the endpoint x=0,
# alternating coefficients, and a weighted Bernstein integrand.
from fractions import Fraction as F
from math import comb,prod
from itertools import product
ncheck=0
for k,delta,t in product(range(1,12),(F(1,8),F(1,83),F(1,123456)),(F(0),F(2,13),F(1),F(7),F(119))):
 v=[1+(j+1)*delta for j in range(k)]
 coeff=[prod(vj/(vj-vi) for j,vj in enumerate(v) if j!=i) for i,vi in enumerate(v)]
 z=sum(c*vi/(vi+t) for c,vi in zip(coeff,v));rr=prod(vi/(vi+t) for vi in v)
 assert z==rr and (1/(1+t))**k<=rr<=prod(v)*(1/(1+t))**k and sum(coeff)==1
 ncheck+=1
for n in range(1,9):
 g=[F((j*j-j-2)%9-4,4) for j in range(n+1)]
 c=[sum(g[j]*comb(n,j)*comb(n-j,i-j)*(-1)**(i-j) for j in range(i+1)) for i in range(n+1)]
 assert sum(map(abs,c))<=3**n*max(map(abs,g))
 for u in (F(1,13),F(1,2),F(11,15)):
  assert sum(cv*u**j for j,cv in enumerate(c))==sum(v*comb(n,j)*u**j*(1-u)**(n-j) for j,v in enumerate(g))
print('%d exact rational distinct-pole identities and 24 exact Bernstein expansions; these test algebra not the actual optimizing spectrum.'%ncheck)

# Independent exact replay: test the entire replacement procedure against
# finite signed atomic laws, not just isolated rational function identities.
from fractions import Fraction as Q
from math import comb,prod
for n in range(2,9):
    d=3; dv=Q(1,(n+d)**2*21**n)
    g=[Q((2*j+5)%7-3,3) for j in range(n+1)]
    coef=[sum(g[j]*comb(n,j)*comb(n-j,i-j)*(-1)**(i-j) for j in range(i+1)) for i in range(n+1)]
    vals=[Q(1)+i*dv for i in range(1,n+d+1)]
    x=[Q(0),Q(1,4),Q(63,64),Q(1),Q(65,64),Q(4),Q(17)]
    for t in x:
        u=1/(1+t)
        s=sum(y*u**(d+j) for j,y in enumerate(coef))
        acc=Q(0)
        for j,y in enumerate(coef):
            vs=vals[:d+j]
            acc+=y*sum((v/(v+t))*prod(w/(w-v) for w in vs if w!=v) for v in vs)
        assert abs(acc-s)<=max(map(abs,g))*3**n*u**d*(prod(vals)-1)
        assert abs(acc-s)<=2*Q(3,21)**n*u**d
print('49 independent exact full filter replacements at zero, cutoff, near-cutoff and tail atoms; no empirical assertion about actual phases.')
