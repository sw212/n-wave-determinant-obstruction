"""Finite diagnostics for §93 method-sharp synthetic, not actual spectra."""
from math import log,log1p,floor,pi,exp
from bisect import bisect_right
from fractions import Fraction as Q

def lw(v,d): return d-2*(v-1)*log1p(d/(4*v))
n=0
for al in (.12,.31,.57,.78):
 for b in (-3,0,10):
  for H in (4000.,12000.,50000.,1e8,1e15,1e30,1e80):
   K=1+floor(H**al); L=log1p(H/K);G=H+2*(K-1)*L+(b+4)*K
   q=round(2*H/(2*pi)); d=(2*H-G)/(q-K)
   if d<1 or G/K<d:continue
   for v in sorted(set([1,2,max(1,K//3),max(1,K-1),K,K+1,2*K,3*K,5*K])):
    D=min(v,K)*G/K+max(0,v-K)*d
    c=abs(b+4)+2*log(4)+d+1
    # subtract H before comparing for very large H (float tolerance stated).
    envelope=(v/K-1)*(H-2*L) if v<=K else 0
    assert lw(v,D)-H<=envelope+c*v+1e-12*max(H,v), (v,K,D)
    n+=1
print(n,'span-envelope checks across both order regimes and scales.')
n=0
# Exact interface fixtures: designate K individual enlarged gaps per packet
# and compare the packet-assigned span count with K+v, even at a tile edge.
for K,q in ((2,15),(4,23),(6,31),(10,41),(13,55)):
 for dv in (0,1,3):
  periods=[(K,q)]*3+[(K+dv,q+4)]*3
  gaps=[];ids=[]
  for i,(k,qq) in enumerate(periods):
   gaps.extend([Q(8*qq,k)]*k+[Q(5*qq,qq-k)]*(qq-k))
   ids.extend([i]*k+[-1]*(qq-k))
  ss=[Q(0)]
  for z in gaps:ss.append(ss[-1]+z)
  for v in range(1,min(17,q-K)):
   cnt=[0]*len(periods)
   for i in range(len(gaps)+1-v):
    hit={k for k in ids[i:i+v] if k>=0}
    assert len(hit)<=1
    if hit:
     j=hit.pop();k,qq=periods[j];cnt[j]+=1
     upper=min(k,v)*Q(8*qq,k)+max(0,v-k)*max(g for g,j in zip(gaps,ids) if j==-1)
     assert ss[i+v]-ss[i]<=upper
    n+=1
   assert all(cc<=k+v for cc,(k,qq) in zip(cnt,periods))
  start=0
  for i,(k,qq) in enumerate(periods):
   x=ss[start]+Q(1,2);y=ss[bisect_right(ss,x)+k-1]-x
   assert y==8*qq-Q(1,2)
   start+=qq
print(n,'exact cross-tile spans, packet counts and endpoint-index checks.')
n=0
for al in (.2,.4,.6,.8):
 for j in range(60,401):
  H=j*log(2);K=1+floor(H**al); L=log1p(H/K)
  for xshift in (0,log(1.5),log(2)):
   Hx=H+xshift; r=floor(Hx**al);assert K-1<=r<=K
   for b in (-5,0,5):
    G=H+2*(K-1)*L+(b+4)*K
    if 4*K<1+log(2)+2*log1p(Hx)+abs(b)+2:continue
    assert G-1>=Hx+2*r*log1p(Hx/(r+1))+b*(r+1)-1e-11
    n+=1
print(n,'rounded observation-order lower bounds with finite safety margin.')
# Independent replay: measure and count arbitrary contiguous spans in periods of
# unequal rational length/density, including orders crossing several packets.
m=0
for h0,h1 in ((90,146),(170,191),(203,316)):
 period=[(h0,4),(h0,4),(h1,7),(h1,7),(h1,7)]
 gaps=[]; labs=[]
 for j,(h,k) in enumerate(period):
  q=h//4; G=Q(3*h,5); gaps.extend([G/k]*k+[(h-G)/(q-k)]*(q-k))
  labs.extend([j]*k+[-1]*(q-k))
 pts=[Q(0)]
 for d in gaps: pts.append(pts[-1]+d)
 for i in range(len(gaps)):
  first=-1;last=-1
  for v in range(1,len(gaps)-i+1):
   lab=labs[i+v-1]
   if lab!=-1:
    if first==-1:first=lab
    last=lab
   d=pts[i+v]-pts[i]
   # Remove incomplete end periods; full-period ratio h/q <=5 uniformly.
   assert d <= 5*v+2*max(h0,h1)
   if first>=0 and last!=first:
    assert v>min(h//4-k for h,k in period)
   m+=1
print(m,'additional exact unequal-period spans, including multiple long packets.')
