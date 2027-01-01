from fractions import Fraction as R
from math import factorial
from functools import lru_cache
# Global closed-cell lower bounds for the cosine transform and weighted blocks.
Z=10**25; h=R(1,256); n=8192
def ceildiv(x,y):return -((-x)//y)
def sincos(x,odd):
    # directed scaled absolute terms for Taylor series, signs applied after rounding
    a=x.numerator; b=x.denominator
    L=a*Z//b if odd else Z; U=ceildiv(a*Z,b) if odd else Z
    lo=0; hi=0
    for j in range(32):
        if j%2==0: lo+=L;hi+=U
        else:lo-=U;hi-=L
        den=b*b*(2*j+odd+1)*(2*j+odd+2)
        L=L*a*a//den;U=ceildiv(U*a*a,den)
    # First omitted absolute term suffices since terms decrease from here.
    assert a*a < b*b*(65+odd)*(66+odd)
    return R(lo-U,Z),R(hi+U,Z)
def kbound():
    v=R(1,2)
    s=lambda j:sum(((-v)**i/factorial(2*i+1) for i in range(j+1)),R(0))
    c=lambda j:sum(((-v)**i/factorial(2*i) for i in range(j+1)),R(0))
    return s(9)/c(10),s(10)/c(9)
km,kp=kbound()
q=[]
scale=10**9
for i in range(n):
    l=i*h;u=l+h;t=(l+u)/2
    if u<=3:
        # b is a probability density, even and decreasing on [0,1/2].
        # At least half the mass has |v|<=1/4. Over t<=3,
        # cos(t*v)>0 globally and exceeds 1-(3/4)^2/2 on the inner half.
        bound=R(1,2)*(1-R(3,4)**2/2)
    else:
        sm,sp=sincos(t/2,1);cm,cp=sincos(t/2,0)
        z=[2*(t*s/k-c)/(t*t-2) for s in (sm,sp) for c in (cm,cp) for k in (km,kp)]
        bound=max(R(0),max(R(0),min(z),-max(z))-h/4)
    v=bound*bound*scale;q.append(v.numerator//v.denominator)
# All boxes are closed, including at the upper face; using cell i for its
# entire closed interval avoids a separate measure-zero argument.
T=[q]
while len(T[-1])>1:
    old=T[-1];T.append([min(old[2*j],old[2*j+1]) for j in range(len(old)//2)])
@lru_cache(None)
def rmin(lo,hi):
    hi=min(hi,n)
    assert 0<=lo<hi
    j=0;ans=scale
    while lo<hi:
        if lo&1:ans=min(ans,T[j][lo]);lo+=1
        if hi&1:hi-=1;ans=min(ans,T[j][hi])
        lo//=2;hi//=2;j+=1
    return ans
def prove(block,Aunits,bden):
    # For integers l=1..block-1, weights=2/(block-l).
    import math
    denom=math.lcm(*range(1,block)); w=[0]+[2*denom//(block-l) for l in range(1,block)]
    seen=certs=affine=depth=0
    stack=[(tuple([0]*(block-1)),tuple([n]*(block-1)),0)]
    while stack:
        lo,hi,lev=stack.pop()
        seen+=1;depth=max(depth,lev)
        if sum(lo)*scale>=Aunits*bden*256:
            affine+=1;continue   # b*span>=a; no need to evaluate q beyond 32
        cost=0
        for ell in range(1,block):
            for i in range(block-ell):
                cost+=w[ell]*rmin(sum(lo[i:i+ell]),sum(hi[i:i+ell]))
        if cost*bden*256+denom*scale*sum(lo)>=denom*Aunits*bden*256:
            certs+=1;continue
        axis=max(range(block-1),key=lambda j:hi[j]-lo[j])
        width=hi[axis]-lo[axis]
        assert width>1,('uncertified',lo,hi,cost/(scale*denom)+sum(lo)/(256*bden))
        mid=(lo[axis]+hi[axis])//2
        a=list(lo);a[axis]=mid
        b=list(hi);b[axis]=mid
        stack.append((tuple(a),hi,lev+1));stack.append((lo,tuple(b),lev+1))
    assert certs+affine==(seen+1)//2
    print(f"PASS all closed dyadic boxes for {block} sites: a={Aunits}/{scale}, b=1/{bden}, nodes={seen}, energy leaves={certs}, span leaves={affine}, max depth={depth}.")
prove(3,3200000,6250)
prove(4,6800000,4000)
# Independent accounting diagnostics; no use of zeta samples or real-valued
# optimization. Every subset of windows is tested, and nonuniform gap
# vectors check the upper bound on the sum of spans.
from itertools import product,combinations
tests=0
for m in (3,4):
 for size in range(m,13):
  for mask in product((0,1),repeat=size-m+1):
   cost={}
   for i,x in enumerate(mask):
    if x:
     for u,v in combinations(range(i,i+m),2):
      cost[u,v]=cost.get((u,v),R(0))+R(2,m-(v-u))
   assert all(c<=2 for c in cost.values())
   gaps=[R((j+2)**2,size+j%3+1) for j in range(size-1)]
   spans=sum((sum(gaps[i:i+m-1]) for i,x in enumerate(mask) if x),R(0))
   assert spans<=(m-1)*sum(gaps)
   tests+=1
print(f"PASS {tests} exact ownership and span checks with arbitrary window masks.")
# Compare constants symbolically by endpoint interval arithmetic. lambda=1/2+1/k.
pl,pu=R('3.14'),R('3.1416'); ll=R(1,2)+1/kp;lu=R(1,2)+1/km
assert R('1.31')<ll<lu<R('1.36')
def cr(m,a,b):
 return (3-lu-2*pu*b*(m-1))/(2-a),(3-ll-2*pl*b*(m-1))/(2-a)
c3=cr(3,R(2,625),R(1,6250));c4=cr(4,R(17,2500),R(1,4000))
assert c3[1]<c4[0]<c4[1]<R('.85')<9/(9*R('1.02')+4*R('.34'))
assert (3-ll+13*pu/500000)/2<c3[0]
print("PASS strict ordering of S10 and both block improvements; high-r Cauchy margin is uniform.")
