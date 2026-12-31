"""Conventions/covering diagnostics for candidate proof; no simulated favorable spectrum."""
from fractions import Fraction as F
from itertools import product
from math import log
import random
r=random.Random(310231)
n=0
# Exhaustively compare true exceptional indices with the tripled-block charge.
for size in range(1,10):
 for e in product((0,1),repeat=size):
  delta=F(7,13);blocks=[(i,j) for i in range(size) for j in range(i+1,size+1) if sum(e[i:j])>delta*(j-i)]
  bad={i for l,t in blocks for i in range(l,t)};chosen=[]
  for l,t in sorted(blocks,key=lambda b: b[0]-b[1]):
   if all(t<=c or d<=l for c,d in chosen):chosen.append((l,t))
  cover={i for l,t in chosen for i in range(l-(t-l),t+(t-l))}
  assert bad<=cover and delta*len(bad)<=3*sum(e)
  n+=1
print(n,'exact maximal-covering replays, all binary excess arrays through nine bins.')
n=0
for trial in range(35):
 h=10;numb=25;rho=F(1,2);N=[];A=[];allpoints={}
 for j in range(numb):
  xs=sorted(r.sample(range(j*h,(j+1)*h),r.randint(1,9)))
  ws=[F(r.randint(0,8),8) for x in xs]
  N.append(len(xs));A.append(sum(ws));allpoints.update(zip(xs,ws))
 e=[abs(ni-h*rho)+abs(ai-h*rho) for ni,ai in zip(N,A)]
 for z in range(120):
  l=r.randrange(0,h*numb-20);t=r.randrange(l+1,h*numb)
  left=r.choice((True,False));right=r.choice((True,False))
  take=[x for x in allpoints if (x>l or left and x==l) and (x<t or right and x==t)]
  lo=l//h;hi=t//h
  for v in (len(take),sum(allpoints[x] for x in take)):
   assert abs(v-rho*(t-l))<=2*rho*h+sum(e[lo:hi+1])
  n+=1
print(n,'random endpoint inclusions and count/clipped-mass interval sandwiches, exact rational arithmetic.')
for n in (10**6,10**7,10**8,10**9):
 d=n**(2/3)*log(n)**(1/3)
 assert abs((d/n)/(log(n)/d)**.5-1)<3e-15
print('Balanced dyadic error checked at four scales.')

# Independent finite lemma check: compute all anchored uncentred averages by brute force.
# Charge exceptional atoms directly, independently of the triple-cover algorithm.
n=0; checked=0
for N in product(range(4), repeat=5):
 h=4; target=2; A=[F(x,2)+F((i+x)%2,2) if x else F(0) for i,x in enumerate(N)]
 e=[abs(x-target)+abs(a-target) for x,a in zip(N,A)]
 for delta in (F(3,8),F(3,4),F(5,4)):
  bad=set()
  for i in range(5):
   for j in range(i+1,6):
    if sum(e[i:j])>delta*h*(j-i):bad.update(range(i,j))
  assert delta*len(bad)*h<=3*sum(e)
  assert sum(N[i] for i in bad)<=target*len(bad)+sum(e)
  for i in range(5):
   for j in range(i+1,6):
    if any(k not in bad for k in range(i,j)):
     for m in [N,A]:
      assert abs(sum(m[i:j])-target*(j-i))<=delta*h*(j-i)
     checked+=1
  n+=1
print(n,'independent weighted exceptional-atom checks;', checked,'simultaneous good anchored blocks.')
