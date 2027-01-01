"""Independent moment-based interval proof for all translated-gap blocks."""
from fractions import Fraction as Q
from math import factorial,lcm
from itertools import product
from functools import lru_cache
N=4096; G=128; S=10**54; D=10**10
def ceil(x):return -((-x.numerator)//x.denominator)
def moment(j):
 # normalized density on [-1,1] proportional to cos(w/sqrt(2)).
 a=sum((Q((-1)**i,2**i*factorial(2*i)*(2*i+2*j+1)) for i in range(17)),Q())
 return a-Q(1,2**17*factorial(34)*(35+2*j)),a
m0=moment(0)
# Integrate the cosine series termwise against interval moments.
def interval(t):
 u=t*t/4;lc=hc=0;p=Q(1)
 for j in range(37):
  lo,hi=moment(j)
  low=p*lo/m0[1];high=p*hi/m0[0]
  if j%2:low,high=-high,-low
  lc+=(low*S).__floor__();hc+=ceil(high*S)
  p=p*u/((2*j+1)*(2*j+2))
 e=ceil(p*S) # integral of next Taylor remainder bounded by p.
 return lc-e,hc+e
# cache moments; avoid repeated rational sums
moment=lru_cache(None)(moment)
def alltabs():
 tab=[]
 for i in range(N):
  t=Q(2*i+1,2*G);lo,hi=interval(t)
  v=max(0,lo,-hi)
  # E|v|<=1/4 by decreasing density on [0,1/2].
  lower=max(Q(),Q(v,S)-Q(1,8*G))
  tab.append((D*lower**2).__floor__())
 return tab
def certify(tab,m,a,b):
 # Independent multi-axis tree, sparse RMQ via overlapping dyadic blocks.
 levels=[tab];k=1
 while 2*k<=N:
  v=levels[-1];levels.append([min(x,y) for x,y in zip(v,v[k:])]);k*=2
 def qmin(lo,hi):
  hi=min(hi,N);assert 0<=lo<hi<=N
  v=(hi-lo).bit_length()-1;w=1<<v
  return min(levels[v][lo],levels[v][hi-w])
 todo=[((0,)*(m-1),(N,)*(m-1))];visited=aff=pos=0
 weights=[0]+[Q(2,m-j) for j in range(1,m)]
 while todo:
  ls,hs=todo.pop();visited+=1
  span=Q(sum(ls),G)
  if b*span>=a:aff+=1;continue
  total=b*span
  for i in range(m-1):
   for j in range(i+1,m):
    total+=weights[j-i]*qmin(sum(ls[i:j]),sum(hs[i:j]))/D
  if total>=a:pos+=1;continue
  assert min(y-x for x,y in zip(ls,hs))>=2, (ls,hs,float(total))
  mid=[(x+y)//2 for x,y in zip(ls,hs)]
  for bits in product(range(2),repeat=m-1):
   todo.append((tuple(mid[i] if z else ls[i] for i,z in enumerate(bits)),
                tuple(hs[i] if z else mid[i] for i,z in enumerate(bits))))
 assert (2**(m-1)-1)*(visited-aff-pos)+1==aff+pos
 return visited,aff,pos
if __name__=='__main__':
 t=alltabs()
 for m,a,b in [(3,Q(2,625),Q(1,6250)),(4,Q(17,2500),Q(1,4000))]:
  print('Independent normalized cosine moments: %d closed cells; %d sites: visited, span leaves, energy leaves ='%(N,m),certify(t,m,a,b))
