from fractions import Fraction as F
from math import factorial
# Directed rational arithmetic, fixed 36-digit output grid.
M=10**36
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
from math import ceil,factorial
from itertools import permutations
t=pi*pi/72;d=6*t;k=I(F(113,50));rho=2/(k*k);s=trig(k/2);B=I(F(1,2))+trig(k/2,True)/(k*s)
a=(1-d)/6;th=a/(rho-B/3+a);r=t+th*(B/3-t);A=th*rho;b=(1-th)*t;omega=pi/d
a0=d-I(F(1,2));a1=d/2-a0
def center(y):
 w,wp,z,zp,g,gp,L=y
 p=(A*(g+k*k*w)+b*omega*omega*z+L)/(A+b+eta0)
 return [wp,g-p,zp,-p,gp,-k*k*g,0]
gamma=2*(1-th)
odd_gap=th*(rho-2/(pi*pi))-gamma*(1-d)*(1-d)/2
assert odd_gap.l>F(".00375")
def overlap(y):
 w,wp,z,zp,v,vp,g,gp,h,hp,L,M,N,f=y
 R1=M-v; R2=N-w
 S=(A*(g+h+k*k*(w+v))+2*L-gamma*(R1+R2))/(A+eta0)
 D=(A*(g-h+k*k*(w-v))+2*b*omega*omega*z-gamma*(R1-R2))/(A+2*b+eta0)
 return [wp,g-(S+D)/2,zp,-D,vp,h-(S-D)/2,gp,-k*k*g,hp,-k*k*h,0,f/2-hp/(k*k),-f/2-gp/(k*k),0]
def step(fn,t,y):
 # outward polynomial Taylor = exp(tM)y; use row norm for exponential tail.
 n=len(y);Bs=[fn([I(int(j==i)) for j in range(n)]) for i in range(n)]
 mat=[[t*col[j] for col in Bs] for j in range(n)]
 C=max(sum(max(abs(u.l),abs(u.h)) for u in row) for row in mat)
 M=max(max(abs(u.l),abs(u.h)) for u in y)
 N=105;err=M*C**(N+1)*3**ceil(C)/factorial(N+1)
 assert err<F(1,10**33),(float(C),float(err))
 v=y[:]; out=y[:]
 for j in range(1,N+1):
  v=[sum(d*x for d,x in zip(row,v) if d.l or d.h)/I(j) for row in mat]
  out=[p+q for p,q in zip(out,v)]
 return [u+I(-err,err) for u in out]
def shoot(W,Z,L,forcing):
 Y=step(center,a0,[I(W),I(0),I(Z),I(0),forcing*k/(2*s),I(0),I(L)])
 # At x=a0, right-hand physical point d-a0=1/2, whose derivative is reversed.
 bl=forcing*k*trig(k/2,True)/(2*s)
 N0=forcing*(1-d)/2+(bl-Y[4])/(k*k)
 Y=step(overlap,a1,Y[:4]+[I(0),I(0)]+Y[4:6]+[bl,forcing*k*k/2,I(L),I(0),N0,I(forcing)])
 return [Y[0]-Y[4],Y[1]+Y[5],Y[2]]
def det(cols):
 x,y,z=cols
 return x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0])
def eval_eta(eta,retain=False):
 global eta0
 eta0=eta
 cols=[shoot(*u) for u in [(1,0,0,0),(0,1,0,0),(0,0,1,0)]]
 rhs=[-v for v in shoot(0,0,0,1)]
 de=det(cols);assert de.l>F("2.1434300215534") and de.h<F("2.1434300215537")
 def sol(j):
  c=cols[:];c[j]=rhs;return det(c)/de
 W,Z,L=[sol(i) for i in range(3)];return W,Z,L,L-3*eta
lo=F('.001119357047693');hi=F('.001119357047695')
fa=eval_eta(I(lo))[-1];fb=eval_eta(I(hi))[-1];assert F("2.1952e-15")<fa.l<=fa.h<F("2.1954e-15") and F("-1.6257e-15")<fb.l<=fb.h<F("-1.6254e-15")
box=I(lo,hi); W,Z,L,phi=eval_eta(box)
Y0=[W,I(0),Z,I(0),k/(2*s),I(0),L]; Y=step(center,a0,Y0)
bl=k*trig(k/2,True)/(2*s);N0=(1-d)/2+(bl-Y[4])/(k*k)
Y1=Y[:4]+[I(0),I(0)]+Y[4:6]+[bl,k*k/2,L,I(0),N0,I(1)]
ps=[]
for j in range(24):
 u=I(F(j,24),F(j+1,24))
 Y=step(center,u*a0,Y0);ps += [Y[4]-center(Y)[1]]
 Y=step(overlap,u*a1,Y1);D=overlap(Y);ps+=[Y[6]-D[1],Y[8]-D[5]]
pm=min(p.l for p in ps);pM=max(p.h for p in ps)
print("range",float(pm),float(pM),"M",float((2/(1-r-box)).l),float((2/(1-r-box)).h))
assert pm>F('.3129') and pM<F('1.4225')
assert d.h<(1-r-box).l
assert F('2.36424928296492')<(2/(1-r-box)).l<=(2/(1-r-box)).h<F('2.36424928296495')
print('opposite signs at the two rational endpoints; 24 whole time cells per interval cover the one-sided ranges of the positive generator')
