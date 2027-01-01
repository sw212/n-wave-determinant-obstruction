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
def main():
 t=pi*pi/72;d=6*t;k=I(F(113,50));rho=2/(k*k);a=(1-d)/6
 s=trig(k/2);B=I(F(1,2))+trig(k/2,True)/(k*s);th=a/(rho-B/3+a);r=t+th*(B/3-t)
 g=th*(rho-1/(2*pi*pi));j=list(range(3,19,2));l=[n*pi/d for n in j]
 u=[F(x,1000000) for x in [-7532,626,2143,-2676,1868,-499,-753,1433]]
 m=[k*(sinc(v-k)+sinc(v+k))/(4*s) for v in l]
 al=[(1-th)*I(F(1,3))*(1-F(1,n*n)) for n in j]
 b=2*sum(x*y for x,y in zip(u,m))-sum(x*x/y for x,y in zip(u,al))
 gram=I(0)
 for i in range(8):
    for h in range(8):
       # Identical symbolic arguments cancel exactly rather than with interval dependency.
       dif=I(0) if i==h else l[i]-l[h]
       gram+=u[i]*u[h]*((sinc(dif)+sinc(l[i]+l[h]))/2-sinc(l[i])*sinc(l[h]))
 T=b-gram/g
 floor=2/(1-r-T/2)
 assert 0<th.l<th.h<1 and g.l>0 and (rho-2/(pi*pi)).l>0
 assert F('0.00085061300222')<T.l<T.h<F('0.00085061300223')
 assert F('2.3623111147')<floor.l<floor.h<F('2.3623111148')
 assert d.h<(1-r-T/2).l
 print('Dual surplus:',float(T.l),'Explicit floor:',float(floor.l),'(2.3623111147, 2.3623111148)')
if __name__=='__main__':main()

