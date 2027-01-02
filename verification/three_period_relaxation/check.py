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
t=pi*pi/72;d=6*t;a=(1-d)/6;h=d-I(F(1,2));ell=(1-d)/2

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
beta=box('.1133','.1134');mu=box('.15715','.15718');g=I(F(1,20));a0=1/(2*pi*pi)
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
coefs=[[502558173883, 723518619328, -196583977682, -38377392235, 9853563226, 211853910], [847096369090, 389833895019, -110955886084, -11046884882, 2413644748, 41237718], [1161838898403, 241172261180, -223874276598, -11529399985, 8256862076, -121894273], [1175742450803, 208746515029, -210140246791, -20279105692, 7647390829, 121894225], [1117382375609, -144642235792, -129202295028, 979928619, 2619833441, -41237759], [1001180840430, -255692009722, -250476235877, -3155399907, 10912832929, -211853971]]
def add(*pp):
 return [sum((p[i] for p in pp if i<len(p)),I(0)) for i in range(max(map(len,pp)))]
def mul(p,q):
 return [sum((v*q[k-j] for j,v in enumerate(p) if 0<=k-j<len(q)),I(0)) for k in range(len(p)+len(q)-1)]
def sc(p,x):return [r*x for r in p]
def primitive(p):return [I(0)]+[v/(i+1) for i,v in enumerate(p)]
def av(p):return sum(primitive(p),I(0))
def inner(f,k):return sum((w[i]*av(mul(p,q)) for i,(p,q) in enumerate(zip(f,k))),I(0))
beta=I(F('.1133483188718'));e=1-d;h=d-I(F(1,2))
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
mlo=I(F('.15716199318129'));mhi=I(F('.15716199318133'))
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
print('three-period infimum inside',float((2/(1-mlo)).l),float((2/(1-mhi)).h))
assert F('2.37293523051837') < (2/(1-mlo)).l
assert (2/(1-mhi)).h < F('2.37293523051849')
