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
def cs(beta,mu):
 u=mu+a*beta;alpha=t*beta
 ks=[sqrt(2/u),sqrt(2/(u-alpha)),sqrt(2/(u+alpha))]
 k0,ksum,kdiff=ks
 return ks,[cos(k0*h),sin(k0*h),cos(ksum*ell),sin(ksum*ell),cos(kdiff*ell),sin(kdiff*ell)]
def data(beta,mu):
 (k,kp,km),(cv,sv,cp,sp,cm,sm)=cs(beta,mu)
 a11=-kp*sp*cv-cp*k*sv
 a12=kp*sp
 a21=cm*cv-sm*k*sv/km
 a22=cm
 b1=kp*sp/2+cp;b2=cm/2-sm/km
 D=a11*a22-a12*a21
 A=(b1*a22-a12*b2)/D;L=(a11*b2-b1*a21)/D
 c1=-km*sm*sv+cm*k*cv;c2=-km*sm
 c3=cp*sv+sp*k*cv/kp;c4=-cp
 odd=c1*c4-c2*c3
 return D,odd,L-3*mu,A,L
def bare(lb):return F(str(lb))
s=sin(I(F(113,100)));k=I(F(113,50));B=I(F(1,2))+cos(k/2)/(k*s);rho=2/(k*k)
th=a/(rho-B/3+a);r=t+th*(B/3-t);beta0=1-th
assert beta0.l>F('.839') and beta0.h<F('.841') and r.h<F('.1540')
mus=box('.1540','.1545');betas=box('.839','.9280')
w1=[];w2=[]
for beta in split(betas,20):
 de,do,*_=data(beta,mus)
 assert de.l*de.h>0 and do.l*do.h>0
 w1.append((de.l,de.h));w2.append((do.l,do.h))
print('det ranges',float(min(a for a,b in w1)),float(max(b for a,b in w1)),float(min(a for a,b in w2)),float(max(b for a,b in w2)))
def root(beta):
 lo=mus.l;hi=mus.h
 assert data(beta,I(lo))[2].l>0 and data(beta,I(hi))[2].h<0
 for _ in range(52):
  mid=(lo+hi)/2
  f=data(beta,I(mid))[2]
  if f.l>0:lo=mid
  elif f.h<0:hi=mid
  else:raise ArithmeticError('root bracket sign indecisive')
 return I(lo,hi)
# Concavity localizes every possible maximizer to one small open interval.
C=F('.92678406');step=F('.0000001'); xs=[C-2*step,C-step,C,C+step]
v=[root(I(x)) for x in xs]
print('mu samples',[(float(x),float(y.l),float(y.h)) for x,y in zip(xs,v)])
assert v[2].l>max(v[1].h,v[3].h)
# For beta >= C-step, use the outer-to-inner left secant to upper-bound every forward slope.
sl=(v[1]-v[0])/I(step)
lo=v[2].l;hi=(v[1]+sl*I(2*step)).h
Mout=2/(1-I(lo,hi));print('method',float(Mout.l),float(Mout.h))
# Positivity on the full maximizing rectangle (not just center/point samples).
bb=I(C-2*step,C+step);muu=mus;
assert data(bb,I(mus.l))[2].l>0 and data(bb,I(mus.h))[2].h<0
(k,kp,km),(cv,sv,cp,sp,cm,sm)=cs(bb,muu)
_,_,_,D,L=data(bb,muu);u=muu+a*bb;al=t*bb
ps=[]
for z in split(I(0,1),16):
 x=h*z;ps += [-D*cos(k*x)/u]
 s0=ell*z
 W=(D*cv+I(F(1,2))-L)*cos(kp*s0)+(-D*k*sv-1)*sin(kp*s0)/kp
 Z=(D*cv+L-I(F(1,2)))*cos(km*s0)+(-D*k*sv+1)*sin(km*s0)/km
 ps+=[(-W/(u-al)-Z/(u+al))/2,(-W/(u-al)+Z/(u+al))/2]
pmin=min(x.l for x in ps);pmax=max(x.h for x in ps)
print('optimizer density ranges',float(pmin),float(pmax))
assert 0<pmin and pmax<2
assert d.h<(1-muu).l

# Half-period at the balanced optimum, using its tight validated mu box.
bb=I(C-step,C+step);muu=I(lo,hi);(k,kp,km),(cv,sv,cp,sp,cm,sm)=cs(bb,muu)
_,_,_,D,L=data(bb,muu);u=muu+a*bb;al=t*bb
x=I(0,F('0.01'));p0=-D*cos(k*x)/u
W=(D*cv+I(F(1,2))-L)*cos(kp*x)+(-D*k*sv-1)*sin(kp*x)/kp
Z=(D*cv+L-I(F(1,2)))*cos(km*x)+(-D*k*sv+1)*sin(km*x)/km
pedge=(-W/(u-al)+Z/(u+al))/2
gap=p0-pedge
print('central, edge, difference',float(p0.l),float(p0.h),float(pedge.l),float(pedge.h),float(gap.l),float(gap.h))
assert gap.l>F('0.1')
def pcenter(x):
 return -D*cos(k*x)/u
def pwing(y,sign):
 W=(D*cv+I(F(1,2))-L)*cos(kp*y)+(-D*k*sv-1)*sin(kp*y)/kp
 Z=(D*cv+L-I(F(1,2)))*cos(km*y)+(-D*k*sv+1)*sin(km*y)/km
 return (-W/(u-al)-sign*Z/(u+al))/2
G=I(0)
for i,(x0,w0) in enumerate([(I(0),ell),(ell,ell),(2*ell,I(F(1,4))-2*ell)]):
 for z in split(I(0,1),64):
  x=x0+w0*z
  opp=pwing(x,-1) if i==0 else pwing(2*ell-x,1) if i==1 else pcenter(I(F(1,2))-x)
  diff=pcenter(x)-opp
  l2=min(diff.l**2,diff.h**2) if diff.l*diff.h>0 else 0
  G+=w0/64*I(l2,max(diff.l**2,diff.h**2))
g=I(F('.00027'));price=I(F('.010'))
assert muu.l-mus.l>g.h and ((1-bb)*t).l>price.h
M3=2/(1-muu-g*price/(g+price)*G/2)
print('half-deficit integral',float(G.l),float(G.h),'conservative floor',float(M3.l),float(M3.h))
assert d.h<(1-muu-g*price/(g+price)*G/2).l

assert G.l>F('.04833830') and G.h<F('.05203923') and M3.l>F('2.36486356202719')
