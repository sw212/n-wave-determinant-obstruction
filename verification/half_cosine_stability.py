"""Finite exact diagnostics for the S15 continuum identities."""
from fractions import Fraction as Q
from itertools import product
def arc(n):
    k=24
    s=sum((Q((-1)**j, n**(2*j+1)*(2*j+1)) for j in range(k)),Q(0))
    return s,s+Q(1,n**(2*k+1)*(2*k+1))
l5,h5=arc(5);l239,h239=arc(239)
p,q=16*l5-4*h239,16*h5-4*l239
tl,th=p**2/72,q**2/72
dl,dh=6*tl,6*th
K=tl-(1+dh/2)**2/(2*p*p)
assert K>Q('0.03618') and 1+dh/2<2*dl
D=1-dh-dh/(300*K)
assert D>0 and (1-tl)/(1+D/2)<Q('0.822')<min(dl,1-th-Q(1,600))
assert Q('2.32219128114269')<2/(1-tl-Q(1,600))<2/(1-th-Q(1,600))<Q('2.32219128114272')
ic=ip=0
for v in product(range(-2,3),repeat=5):
    u=(0,0)+v+(0,0)
    # Second differences have exactly zero sum and first moment.
    g=[x-2*y+z for x,y,z in zip(u,u[1:],u[2:])]
    assert sum(g)==sum(i*x for i,x in enumerate(g))==0
    primitive=mass=area=Q(0)
    for x in g:
        area+=mass+Q(x,2)
        primitive+=mass**2+mass*x+Q(x*x,3)
        mass+=x
    C=Q(sum(x*x for x in g),3)+sum(x*y*abs(i-j) for i,x in enumerate(g) for j,y in enumerate(g))
    assert area==mass==0 and C==-2*primitive
    ic+=1
    for d in range(4,7):
        assert len(g)<2*d and 2*abs(sum(x*y for x,y in zip(g,g[d:])))<=sum(x*x for x in g)
        ip+=1
print(ic,'signed mean-matched primitive/interaction identities;',ip,'disjoint-slice overlap bounds;')
print('rational enclosures verify coercivity, fold admissibility and 2.32219128114270... floor.')
