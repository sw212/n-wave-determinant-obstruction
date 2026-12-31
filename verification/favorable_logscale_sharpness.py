"""Exact synthetic time-change arithmetic; normalized coordinates use rho=1, a=1/4."""
from fractions import Fraction as F
from math import floor, ceil
def bt(t,h):
    v=t%(2*h)
    return t+min(v,2*h-v)*F(1,4)
def inv(n,h):
    q,r=divmod(n,2*h)
    return q*2*h+(r*F(4,5) if r<=h*F(5,4) else h+(r-h*F(5,4))*F(4,3))
c=g=0
for h in [F(3,2),F(9,4),F(31,5),F(23),F(91,2)]:
  for n in range(1,220):
    s=inv(n,h)
    assert bt(s,h)==n and F(4,5)<=inv(n+1,h)-s<=F(4,3)
    for v in range(1,20):
      assert inv(n+v,h)-s<=F(4*v,3);g+=1
  for b in range(1,18):
    for j in range(32):
      l=2*j*h;t=l+(2*b+1)*h
      assert bt(t,h)-bt(l,h)==(t-l)+h/4
      assert abs((floor(bt(t,h))-floor(bt(l,h)))-(t-l)-h/4)<=1
      c+=1
print(g,"exact bounded multi-step spans;",c,"exact oscillatory interval excess checks.")
from bisect import bisect_left,bisect_right
from math import log,pi,sqrt
rho=1/(2*pi);amp=rho/4
def half(x):
    return x/(2*int(x/(2*log(x))))
def B(t):
    if t<256:return rho*t
    x=2**(int(t).bit_length()-1);h=half(x);z=(t-x)%(2*h)
    return rho*t+amp*min(z,2*h-z)
def inverse(n):
    l,u=0.,(n+1)/rho
    for i in range(57):
        m=(l+u)/2
        if B(m)<n:l=m
        else:u=m
    return (l+u)/2
atoms=[inverse(i) for i in range(1,5000)]
assert max(abs(B(y)-i) for i,y in enumerate(atoms,1))<4e-12
cnt=0
for x in range(600,10001,117):
 for factor in (8,9,11,14,17):
    Q=5*log(2+x);L=factor*Q;T=x+L
    if L>x:continue
    pts=atoms[bisect_right(atoms,x):bisect_left(atoms,T)]
    # Removing k heaviest atoms is the worst possible erasure of k points.
    for k in (0,1,len(pts)//2,len(pts),len(pts)+5):
       assert sum(2/y for y in pts[k:])+2*k/T >= (2/T)*(rho*L-sqrt(2*Q*L)/pi-2)-1e-12
       cnt+=1
cnt2=0
for x in (1500,3000,3800,4400,6700,7500,10240):
 cut=2**(x.bit_length())
 lo,hi=max(((x,cut),(cut,2*x)),key=lambda ab:ab[1]-ab[0])
 assert hi-lo>=x/2
 tile=2**(lo.bit_length()-1);h=half(tile)
 for b in (1,3,5):
    for y in atoms[bisect_left(atoms,lo+(2*b+3)*h):bisect_right(atoms,hi-(2*b+3)*h)]:
       left=tile+2*h*int((y-tile)/(2*h));t=left+(2*b+1)*h
       assert lo<=left<=y<=t<=hi and abs(bisect_right(atoms,t)-bisect_left(atoms,left)-(rho*(t-left)+amp*h))<=1.00001
       cnt2+=1
print(cnt,"worst-case erasures on true-slope dyadic tiles;",cnt2,"non-dyadic, occupied-start witness windows.")
