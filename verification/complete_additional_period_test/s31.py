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

d=I(F(23,25));half=I(F(1,2))
mu=I(F('.15737789554043'));lam=I(F('.14279053238086'));c=1-mu
wtop=(1-c/d)/(c/half-c/d);g=I(F('.04'));a0=1/(2*pi*pi)
G=(1-lam)*mu*F(3,2)+lam*(1-c*(wtop*half+(1-wtop)*d))-g-a0
h=d-half;ell=1-d
u=-(1-lam)*mu/2-lam*c*wtop*half;v=-lam*c*(1-wtop)*d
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
assert ratio.h < F('.757')
def add(*pp):
 return [sum((p[i] for p in pp if i<len(p)),I(0)) for i in range(max(map(len,pp)))]
def mul(p,q):
 return [sum((v*q[k-j] for j,v in enumerate(p) if 0<=k-j<len(q)),I(0)) for k in range(len(p)+len(q)-1)]
def sc(p,x):return [r*x for r in p]
def primitive(p):return [I(0)]+[v/(i+1) for i,v in enumerate(p)]
def av(p):return sum(primitive(p),I(0))
def inner(f,k):return sum((w[i]*av(mul(p,q)) for i,(p,q) in enumerate(zip(f,k))),I(0))

cs=[[613831943410,291505794924,-57895036867,-3025743880,678326690,12871752,-2993052,-5914],
[566401327138,1282451819239,-497376976451,-233424591271,63791031298,14438207815,-3751399485,-50862499],
[1278453525146,15397412290,-53473212891,-61671635,452864536,1781254,-1752024,6168],
[1240768952844,89924132951,-50949378903,-1732774236,435705662,8602409,-1709659,-5923],
[1192478555782,108085177699,-727861590110,-89313429669,77930877301,9138319451,-4107449056,50865740],
[845105157064,-169398155343,-62818611016,243788502,697580744,5212993,-3035731,6198]]

edges=[I(0),ell,h,half,half+ell,d,I(1)];w=[b-a for a,b in zip(edges,edges[1:])]
p=[[I(F(j,10**12)) for j in rr] for rr in cs];mass=sum(dx*av(rr) for dx,rr in zip(w,p));p=[sc(z,1/mass) for z in p]
from math import comb
assert min(sum(z[k]*F(comb(i,k),comb(7,k)) for k in range(i+1)).l for z in p for i in range(8))>0
n=inner(p,p);V=[];y=sum((dx*av(mul(z,[l,dx])) for l,dx,z in zip(edges,w,p)),I(0));slope=I(-1);z0=[I(0)]
for dx,z in zip(w,p):
 v=add([y,slope*dx],sc(primitive(primitive(z)),2*dx*dx));V.append(v);y=sum(v);slope+=2*dx*av(z)
C=inner(p,V);Ah=[];Dh=[];Ds=[];T=[]
for i,z in enumerate(p):
 halfswap=p[(i+3)%6];longswap=p[5-i] if i in (0,5) else z0
 ah=add(sc(z,F(3,2)),sc(halfswap,-F(1,2)));dh=sc(add(z,halfswap),half);ds=sc(add(z,longswap),d)
 Ah.append(ah);Dh.append(dh);Ds.append(ds)
 t=add(sc(ah,(1-lam)*mu),sc(z,lam),sc(dh,-lam*c*wtop),sc(ds,-lam*c*(1-wtop)));T.append(t)
Y=C+inner(p,T)-3*mu;Z=[add(v,t) for v,t in zip(V,T)];mean=sum(dx*av(z) for dx,z in zip(w,Z));Z=[add(z,[-mean]) for z in Z]
rs=inner(Z,Z);bound=Y-rs/g
print('residual squared, trial surplus, global surplus',float(rs.h),float(Y.l),float(bound.l))
assert bound.l>0
Jh=inner(p,Dh);Js=inner(p,Ds);a=n-Jh;F0=3-n
mhi=I(F('.15737789554051'));cup=1-mhi
assert a.l>0 and (F0-C-a).l>0 and (cup-half).l>0 and (d-cup).l>0
slacks=[F0-C-a-cup*(3-j-a/x) for x,j in [(I(1),n),(half,Jh),(d,Js)]]
print('upper charge and min slack',float(a.l),min(float(z.l) for z in slacks))
assert min(z.l for z in slacks)>0
print('three-period crossing bracket',float((2/c).l),float((2/cup).h))
assert (2/c).l>F('2.3735432401013') and (2/cup).h<F('2.3735432401017')

# Every individual period z in [.80,.842] excludes the high-triple sublevel.
# m*w and (1-m)*w dependence: c*w=(1-c/s)/(1/h-1/s) is affine in c.
mt=mhi+I(F('.000000005')); delta=mt-mu;Rmax=I(F('.0012'))
derivative=(1-lam)*2+lam*(2*half*half+2*d*d)/(d-half)
budget=3+3*derivative
assert (g*Rmax*Rmax-2*sqrt(rs)*Rmax).l>(budget*delta).h and (g*Rmax-sqrt(rs)).l>0
def affine(poly,a,b):
 out=[I(0)]
 for vv in reversed(poly):out=add(mul(out,[a,b]),[vv])
 return out
def numerator(s,which):
 overlaps=[(0,4),(1,4),(1,5)] if which==0 else [(0,4),(0,5),(1,5)]
 cuts=[I(0),ell,d-s,1-s] if which==0 else [I(0),d-s,ell,1-s]
 R=I(0)
 for (i,j),L,H in zip(overlaps,cuts,cuts[1:]):
    width=H-L
    if width.h==0:continue
    assert width.l>=0
    P=affine(p[i],(L-edges[i])/w[i],width/w[i])
    Q=affine(p[j],(L+s-edges[j])/w[j],width/w[j])
    R+=width*av(mul(P,Q))
 return (1-s)*(mt*(3-(1+s)*n)-C)+2*mt*s*s*R
def bernhi(a,b,k):
 N=17;val=[numerator(I(a+(b-a)*F(j,N)),k) for j in range(N+1)];coeff=[I(0)];term=[I(1)]
 for j in range(N+1):
    coeff=add(coeff,sc(term,val[0]))
    val=[s-r for r,s in zip(val,val[1:])]
    term=mul(term,[I(-F(j,j+1)),I(F(N,j+1))])
 return max(sum(coeff[k]*F(comb(i,k),comb(N,k)) for k in range(i+1)).h for i in range(N+1))
qtop=I(F(421,500));L=3*(1+mt*(1+qtop+qtop*qtop/(1-qtop)))
assert n.h<F('1.05') and L.h<6 and (1-mt-qtop).l>0
for k,(a,b) in enumerate([(F(4,5),F(21,25)),(F(21,25),F(421,500))]):
 upper=bernhi(a,b,k);margin=I(upper)/(1-I(a))+L*Rmax
 assert upper<0 and margin.h<F('-.002')
 print('individual period range, Bernstein upper, near-trial slack upper',float(a),float(b),float(upper),float(margin.h))
print('three plus arbitrary one in range, method floor',float((2/(1-mt)).l))
