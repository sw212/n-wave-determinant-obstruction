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
old=pi*pi/12;d=I(F(421,500));a=(1-d)/6;h=d-I(F(1,2));ell=(1-d)/2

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
beta=box('.10082','.10084');mu=box('.15729','.15732');g=I(F(1,20));a0=1/(2*pi*pi)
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
def add(*pp):
 return [sum((p[i] for p in pp if i<len(p)),I(0)) for i in range(max(map(len,pp)))]
def mul(p,q):
 return [sum((v*q[k-j] for j,v in enumerate(p) if 0<=k-j<len(q)),I(0)) for k in range(len(p)+len(q)-1)]
def sc(p,x):return [r*x for r in p]
def primitive(p):return [I(0)]+[v/(i+1) for i,v in enumerate(p)]
def av(p):return sum(primitive(p),I(0))
def inner(f,k):return sum((w[i]*av(mul(p,q)) for i,(p,q) in enumerate(zip(f,k))),I(0))
# Frozen finite-coefficient trial; signed continuum is not restricted to this grid.
from pathlib import Path
C0=[[int(z) for z in l.split()] for l in Path(__file__).with_name('s29polys.txt').read_text().splitlines()]
assert len(C0)==500 and all(len(l)==3 for l in C0)
w=[I(F(1,500)) for i in C0]; edges=[I(F(i,500)) for i in range(501)]
p=[[I(F(j,10**12)) for j in c] for c in C0]
mass=sum(a*av(b) for a,b in zip(w,p));p=[sc(z,1/mass) for z in p]
assert all(z[0].l+sum(min(F(0),v.l) for v in z[1:])>0 for z in p)
mean=sum(u*av(mul(z,[s,u])) for u,z,s in zip(w,p,edges));V=[];y=mean;b=I(-1)
for z,u in zip(p,w):
 poly=add([y,b*u],sc(primitive(primitive(z)),2*u*u))
 V.append(poly);y=sum(poly,I(0));b+=2*u*av(z)
C=inner(p,V);n=inner(p,p);F0=3-n
As=[];Bs=[]
for k in (250,420,421):
 st=I(F(k,500));As.append([add(sc(z,1+st),sc(p[i-k] if i>=k else [I(0)],-st*st/(1-st)),sc(p[i+k] if i+k<500 else [I(0)],-st*st/(1-st))) for i,z in enumerate(p)])
 Bs.append(3-inner(p,As[-1]))
assert all(B.l>0 for B in Bs) and C.h<F0.l and n.h<F('1.05')
t=I(F('.0032914545559253'));bq=I(F('.1004954921208200'));weights=[1-t-bq,t,bq];beta=bq/(1-t)
assert F('.10082')<=beta.l<=beta.h<=F('.10084')
mlo=I(F('.157300453009052'));mhi=I(F('.157300453009061'))
assert F('.15729')<=mlo.l<=mlo.h<=F('.15732') and mhi.h<(1-d).l
r=I(F(21,25));gR=-2/(pi*pi)+mlo*(1+r-r*r/(1-r));G=(1-t)*g+t*gR
A=[add(*[sc(a[i],wz) for wz,a in zip(weights,As)]) for i in range(500)]
Y=C-mlo*sum(B*wz for B,wz in zip(Bs,weights))
Z=[add(v,sc(x,mlo)) for v,x in zip(V,A)];lam=sum(u*av(z) for u,z in zip(w,Z))
Z=[add(z,[-lam]) for z in Z];rs=inner(Z,Z)
low=Y-rs/G
print('mixed gap, trial surplus, residual squared, global surplus',float(G.l),float(Y.l),float(rs.h),float(low.l))
print('three primal surpluses at upper',*[float((C-mhi*B).h) for B in Bs])
print('joint interval',float((2/(1-mlo)).l),float((2/(1-mhi)).h))
assert min(G.l,low.l)>0 and max((C-mhi*B).h for B in Bs)<0
def affine(poly,a,b):
 out=[I(0)]
 for v in reversed(poly):out=add(mul(out,[a,b]),[v])
 return out
# old sits strictly between 411/500 and 412/500. Exactly 89 long + 88 short overlaps.
dx=w[0];delta=old-411*dx;u=delta/dx
assert 0<u.l<=u.h<1
Rold=I(0)
for i in range(89):
 z=affine(p[i],I(0),1-u);zz=affine(p[i+411],u,1-u)
 Rold+=(dx-delta)*av(mul(z,zz))
 if i<88:
  z=affine(p[i],1-u,u);zz=affine(p[i+412],I(0),u)
  Rold+=delta*av(mul(z,zz))
B0=3-(1+old)*n+2*old*old*Rold/(1-old)
print('old budget and slack',float(B0.l),float((mlo*B0-C).l))
assert (mhi*B0-C).l>F('.00005')
# Close-to-optimal trials in the rational four-test system pass the old period.
margin=I(F('4e-6')); mt=mhi+I(F('1e-14'))
assert (G*margin*margin-2*sqrt(rs)*margin).l>((mt-mlo)*17).h and (G*margin-sqrt(rs)).l>0
assert (3*(1+mlo*(1+old+old*old/(1-old)))).h<6
assert (mlo*B0-C-6*margin).l>F('.00009')
# Cheaper comparator when r is removed. No optimization theorem used here:
# these six quintics are an explicit admissible h,q,old witness.
oldcs=[[523995072103,632585636302,-165810997327,-26458023283,6689098615,117990935],[797498663468,533984365328,-173110297899,-25382621578,6283023185,135118794],[1190080311459,179172301839,-182488149862,-6670027940,5391513153,-74864104],[1185411084546,184622349600,-170897795715,-14147383867,5017192897,74863999],[1139408251300,-137423591520,-210208835501,-1100659312,6958617388,-135118887],[971118777345,-248935920952,-203870566019,-1478280834,7279053633,-117991072]]
ee=1-d;hh=d-I(F(1,2));edges=[I(0),ee,hh,I(F(1,2)),I(F(1,2))+ee,d,I(1)]
w=[b-a for a,b in zip(edges,edges[1:])];pw=[[I(F(j,10**12)) for j in c] for c in oldcs];mass=sum(x*av(z) for x,z in zip(w,pw))
pw=[sc(z,1/mass) for z in pw]
assert all(z[0].l+sum(min(F(0),v.l) for v in z[1:])>0 for z in pw)
Cw=I(0);c0=I(0);nw=inner(pw,pw)
for dx,z in zip(w,pw):
 cmap=add([c0],sc(primitive(z),dx));Cw+=2*dx*av(mul(cmap,add([I(1)],sc(cmap,-1))));c0=sum(cmap,I(0))
Rhalf=sum(w[i]*av(mul(pw[i],pw[i+3])) for i in range(3));Rq=w[0]*av(mul(pw[0],pw[5]))
ro=I(0);cuts=[I(0),d-old,ee,1-old]
for i,j,L,H in zip((0,0,1),(4,5,5),cuts,cuts[1:]):
 W=H-L;assert W.l>0;ro+=W*av(mul(affine(pw[i],(L-edges[i])/w[i],W/w[i]),affine(pw[j],(L+old-edges[j])/w[j],W/w[j])))
mc=I(F('.15730044'));BC=[3-(1+s)*nw+2*s*s*rr/(1-s) for s,rr in zip([I(F(1,2)),old,d],[Rhalf,ro,Rq])]
assert (3-nw-Cw).l>0 and (1-mc-d).l>0 and all((mc*B-Cw).l>0 for B in BC)
print('without r, explicit cost and minimum slack',float((2/(1-mc)).h),min(float((mc*B-Cw).l) for B in BC))
assert (2/(1-mc)).h<F('2.373325080')
assert (2/(1-mlo)).l>F('2.37332511586300')
assert (2/(1-mhi)).h<F('2.37332511586305')
