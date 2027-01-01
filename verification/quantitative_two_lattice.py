from fractions import Fraction as Q
from itertools import product
# Alternating arctan enclosures under pi/4=2atan(1/3)+atan(1/7).
def atan(q):
 n=18; y=sum(((-1)**i*q**(2*i+1)/(2*i+1) for i in range(n)),Q())
 return y,y+q**(2*n+1)/(2*n+1)
a,b=atan(Q(1,3));f,g=atan(Q(1,7))
pl,pu=4*(2*a+f),4*(2*b+g);tl,tu=pl**2/72,pu**2/72
eta,e,d=Q(1,1000),Q(1,100000),Q(9,10)
assert 6*tu<d and e/(2*eta*(1-eta)) < (d-6*tu)**2
# Bound both terms in sqrt U; the first bound is raised to fourth power.
assert Q(32,9)*eta**3/tl < Q(13,1000)**4 and e/tl < Q(9,1000)**2
assert d+4*d*Q(22,1000)<Q(98,100)
assert (1-tl)/Q(101,100)<d
assert (1-tl)/Q(101,100)<1-tu-e/2
assert Q('2.31771957977961')<2/(1-tl-e/2)<=2/(1-tu-e/2)<Q('2.31771957977963')
# Test integral overlap ownership for every allowable contiguous central run in these small grids.
cases=0
for hist in product(range(3),repeat=5):
 for k in (3,4):
  for i in range(5):
   for j in range(i,min(5,i+k)):
    # Central cells i..j number <= k, so cannot contain members of a k-separated pair.
    h=list(hist);u=sum(x*x for n,x in enumerate(h) if not i<=n<=j);a=sum(x*x for x in h)
    z=sum(h[n]*h[n+k] for n in range(5-k))
    assert z*z<=4*a*u
    cases+=1
print(cases,'exact tail-pair covering checks; quantitative tail, periodization and gap comparisons PASS.')
