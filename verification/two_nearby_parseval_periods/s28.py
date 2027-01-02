from fractions import Fraction as F
from math import factorial
# Directed rational arithmetic, fixed 30-digit output grid.
M=10**30
class I:
 def __init__(self,l,h=None):
    if isinstance(l,I): self.l,self.h=l.l,l.h;return
    l=F(l);h=l if h is None else F(h)
    self.l=F((l*M)//1,M);self.h=-F((-h*M)//1,M)
 def __add__(a,b):
    b=I(b);return I(a.l+b.l,a.h+b.h)
 __radd__=__add__
 def __neg__(a):return I(-a.h,-a.l)
 def __sub__(a,b):return a+-I(b)
 def __rsub__(a,b):return I(b)+-a
 def __mul__(a,b):
    b=I(b);s=[x*y for x in [a.l,a.h] for y in [b.l,b.h]];return I(min(s),max(s))
 __rmul__=__mul__
 def inv(a):
    assert a.l*a.h>0
    return I(1/a.h,1/a.l)
 def __truediv__(a,b):return a*I(b).inv()
 def __rtruediv__(a,b):return I(b)*a.inv()
def arct(a):
    x=F(1,a);terms=[(-1)**i*x**(2*i+1)/(2*i+1) for i in range(28)];lo=sum(terms)
    return I(lo,lo+x**57/57)
pi=16*arct(5)-4*arct(239)
def trig(x,even=False):
    x=I(x);j=round((x.l+x.h)/(2*(pi.l+pi.h)));q=x-2*j*pi;z=(q.l+q.h)/2
    assert abs(z)<4
    m=41;index=int(not even)
    v=sum((-1)**i*z**(2*i+index)/factorial(2*i+index) for i in range(m))
    err=abs(z)**(2*m+index)/factorial(2*m+index)+(q.h-q.l)/2
    return I(v-err,v+err)
def sinc(x):return I(1) if x.l==x.h==0 else 2*trig(x/2)/x
from math import isqrt, factorial
def sqrt(x):
 x=I(x);assert x.l>0
 return I(F(isqrt((x.l*M*M)//1),M),F(isqrt((x.h*M*M)//1)+1,M))
def box(lo,hi):return I(F(str(lo)),F(str(hi)))
def sin(x):return trig(x)
def cos(x):return trig(x,True)
def split(x,n):
 return [I(x.l+(x.h-x.l)*j/n,x.l+(x.h-x.l)*(j+1)/n) for j in range(n)]
old=pi*pi/12;d=I(F(21,25));a=(1-d)/6;h=d-I(F(1,2));ell=(1-d)/2

# Signed continuum Hessian gap: intervals in both free parameters at once.
from itertools import permutations
def det(M):
 n=len(M); ans=I(0)
 for p in permutations(range(n)):
  sign=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
  v=I(sign)
  for i,j in enumerate(p):v=v*M[i][j]
  ans+=v
 return ans
def minor(M,i,j):
 return [[x for k,x in enumerate(row) if k!=j] for l,row in enumerate(M) if l!=i]
beta=box('.10473','.10475');mu=box('.15728','.15730');g=I(F(1,20));a0=1/(2*pi*pi)
G=mu*((1-beta)*F(3,2)+beta*(1+d)) -g-a0
h=d-I(F(1,2));ell=1-d
u=-mu*(1-beta)/2; v=-mu*beta*d*d/(1-d)
inte=I(0)
for offsets,lo,hi in [([I(0),I(F(1,2)),h,d],I(0),ell),([I(0),I(F(1,2))],ell,h)]:
 n=len(offsets)
 mat=[[G if i==j else u if {i,j} in [{0,1},{2,3}] else v if {i,j}=={0,3} else I(0) for j in range(n)] for i in range(n)]
 minors=[det([row[:k] for row in mat[:k]]) for k in range(1,n+1)]
 assert all(x.l>0 for x in minors)
 b=I(0)
 for i,oi in enumerate(offsets):
  for j,oj in enumerate(offsets):
   e=((-1)**(i+j))*det(minor(mat,j,i))/minors[-1]
   J=(hi-lo)*cos(pi*(oi-oj))+(sin(pi*(2*hi+oi+oj))-sin(pi*(2*lo+oi+oj)))/(2*pi)
   b+=e*J
 inte+=b
 print('sheet count, principal lower bounds',n,[format(float(x.l),'.9f') for x in minors])
ratio=3*a0*inte
print('rank-one relative norm',float(ratio.l),float(ratio.h))
assert ratio.h < F('0.78')
coefs=[[521780090913,641808080991,-168912905933,-27540644036,6974480154,125688924],[802716884624,518460336781,-166246185003,-23492226353,5752080953,121128362],[1187309611951,185142191280,-186583071168,-7082069770,5644806611,-78980442],[1184352488462,187085836121,-174750245147,-14707352485,5249904662,78980337],[1137312019364,-139105253348,-200999094648,-727381283,6357722993,-121128454],[974234791015,-249886702272,-208431067758,-1614166128,7602925117,-125689061]]
def add(*pp):
 return [sum((p[i] for p in pp if i<len(p)),I(0)) for i in range(max(map(len,pp)))]
def mul(p,q):
 return [sum((v*q[k-j] for j,v in enumerate(p) if 0<=k-j<len(q)),I(0)) for k in range(len(p)+len(q)-1)]
def sc(p,x):return [r*x for r in p]
def primitive(p):return [I(0)]+[v/(i+1) for i,v in enumerate(p)]
def av(p):return sum(primitive(p),I(0))
def inner(f,k):return sum((w[i]*av(mul(p,q)) for i,(p,q) in enumerate(zip(f,k))),I(0))
beta=I(F('.1047366046509'));e=1-d;h=d-I(F(1,2))
edges=[I(0),e,h,I(F(1,2)),I(F(1,2))+e,d,I(1)]
w=[b-a for a,b in zip(edges,edges[1:])]
p=[[I(F(j,10**12)) for j in c] for c in coefs]
mass=sum((a*av(b) for a,b in zip(w,p)),I(0))
p=[sc(z,1/mass) for z in p]
# Positive by lower power-basis bound on the unit interval.
assert all(z[0].l+sum(min(F(0),v.l) for v in z[1:])>0 for z in p)
mean=sum((u*av(mul(z,[s,u])) for u,z,s in zip(w,p,edges)),I(0));V=[];y=mean;b=I(-1)
for z,u in zip(p,w):
 poly=add([y,b*u],sc(primitive(primitive(z)),2*u*u))
 V.append(poly);y=sum(poly,I(0));b+=2*u*av(z)
C=inner(p,V);n=inner(p,p);F0=3-n
Ah=[];Ad=[]
for i in range(6):
 Ah.append(add(sc(p[i],I(F(3,2))),sc(p[(i+3)%6],I(F(-1,2)))))
 Ad.append(add(sc(p[i],1+d),sc(p[5-i],-d*d/(1-d))) if i in (0,5) else sc(p[i],1+d))
Bh=3-inner(p,Ah);Bd=3-inner(p,Ad)
assert min(Bh.l,Bd.l)>0 and C.h<F0.l
mlo=I(F('.15728757614527'));mhi=I(F('.15728757614531'))
assert mhi.h<(1-d).l
Y=C-mlo*((1-beta)*Bh+beta*Bd)
Z=[add(v,sc(x,mlo*(1-beta)),sc(y,mlo*beta)) for v,x,y in zip(V,Ah,Ad)]
lam=sum((u*av(z) for u,z in zip(w,Z)),I(0))
Z=[add(z,[-lam]) for z in Z]
rs=inner(Z,Z)
low=Y-rs/g
print('saddle residual squared',float(rs.l),float(rs.h),'certified surplus',float(low.l))
print('two primal surpluses at upper endpoint',float((C-mhi*Bh).h),float((C-mhi*Bd).h))
assert low.l>0 and (C-mhi*Bh).h<0 and (C-mhi*Bd).h<0
# Positive budget for old period at the rational-period extremal trial.
# Correlation split at the two interior breaks at d-old and e.
def affine(poly,a,b):
 out=[I(0)]
 for v in reversed(poly):out=add(mul(out,[a,b]),[v])
 return out
cuts=[I(0),d-old,e,1-old];R=I(0)
for i,j,L,H in zip((0,0,1),(4,5,5),cuts,cuts[1:]):
 W=H-L
 assert W.l>0
 f=affine(p[i],(L-edges[i])/w[i],W/w[i])
 k=affine(p[j],(L+old-edges[j])/w[j],W/w[j])
 R+=W*av(mul(f,k))
Bo=3-(1+old)*n+2*old*old*R/(1-old)
assert Bo.l>0 and (mhi*Bo-C).l>F('.00015')
print('old period B and primal slack',float(Bo.l),float(Bo.h),float((mhi*Bo-C).l))
print('three and four-period method bracket',float((2/(1-mlo)).l),float((2/(1-mhi)).h))
# Uniform strict slack for EVERY near-optimal rational-three trial, so adding
# the prior irrational period leaves its infimum exactly unchanged.
mtop=mhi+I(F('1e-13'));q0=I(F('0.000008'))
# Bmix < 17 since n<3 and 2R_s<=n (disjoint support at s>=1/2).
assert Y.l>0 and (g*q0*q0-2*sqrt(rs)*q0).l > ((mtop-mlo)*17).h
assert (g*q0-sqrt(rs)).l>0 # monotone quadratic on [q0,infinity)
# Norm(A_old)<=1+old+old^2/(1-old); norm(distance kernel)<=1.
assert n.h<F('1.05') and (3*(1+mlo*(1+old+old*old/(1-old)))).h<6
assert (mlo*Bo-C).l>F('.0001566') and (mlo*Bo-C-6*q0).l>F('.0001')
assert (2/(1-mlo)).l>F('2.37328885084144')
assert (2/(1-mhi)).h<F('2.37328885084157')
print('uniform signed L2 radius',float(q0.h),'prior-period surplus after perturbation',float((mlo*Bo-C-6*q0).l))
# Uniform continuum slack for s in [4/5,33/40]. Same three x-subcells
# throughout; the numerator (1-s)(m*B_s-C) is a polynomial of degree <=13.
from math import comb
def range_R(s,pairs):
 if pairs=='middle':cuts=[I(0),d-s,e,1-s];coords=[(0,4),(0,5),(1,5)]
 elif pairs=='above':cuts=[I(0),1-s];coords=[(0,5)]
 val=I(0)
 for (i,j),L,H in zip(coords,cuts,cuts[1:]):
  W=H-L
  assert W.l>0
  z=affine(p[i],(L-edges[i])/w[i],W/w[i])
  zz=affine(p[j],(L+s-edges[j])/w[j],W/w[j])
  val+=W*av(mul(z,zz))
 return val
def Q(s,m,rf):return (1-s)*(m*(3-(1+s)*n)-C)+2*m*s*s*range_R(s,rf)
N=13;start=F(4,5);end=F(33,40)
vals=[Q(I(start+(end-start)*F(j,N)),mlo,'middle') for j in range(N+1)]
# Newton forward interpolation at equally spaced nodes; expand in powers
# of u=(s-start)/(end-start), then change to degree-13 Bernstein form.
pp=[I(0)];term=[I(1)]
for j in range(N+1):
 pp=add(pp,sc(term,vals[0]))
 vals=[b-a for a,b in zip(vals,vals[1:])]
 term=mul(term,[I(-F(j,j+1)),I(F(N,j+1))])
bern=[sum(pp[k]*F(comb(i,k),comb(N,k)) for k in range(i+1)) for i in range(N+1)]
bmin=min(x.l for x in bern)
assert bmin > F('.000015')
margin=I(bmin)/(1-I(start))-6*q0
assert margin.l>0
print('interval [0.8,0.825], minimum Bernstein numerator, uniform slack',float(bmin),float(margin.l))
# A fifth test excludes an open neighborhood of that complete near-minimal
# set, not just the trial polynomial. If c<=s, 2/c already exceeds floor.
s=I(F(421,500));mtest=mhi+I(F('1e-11')); tmax=I(F('.000060'))
assert (1-mtest).l>s.h
assert (g*tmax*tmax-2*sqrt(rs)*tmax).l>((mtest-mlo)*17).h and (g*tmax-sqrt(rs)).l>0
assert (3*(1+mtest*(1+s+s*s/(1-s)))).h<6
# Upper bound the fifth-test slack of the witness at mtest; its budget
# is positive. If an advancing trial passed, B_s(p)>0, and hence at mtest
# its slack would also be nonnegative; even its mtest slack is negative.
neg=Q(s,mtest,'above')/(1-s)+6*tmax
assert neg.h<F('-.00010')
assert (2/(1-mtest)).l>F('2.3732888508697')
print('fifth period, maximum near-optimal slack and resulting floor',float(s.h),float(neg.h),float((2/(1-mtest)).l))
