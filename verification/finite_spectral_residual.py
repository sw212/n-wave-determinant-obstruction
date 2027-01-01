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
 assert 0<th.l<th.h<1 and (2*pi-k).l>0
 ns=list(range(3,34,2));L=[n*pi/d for n in ns]
 withk=lambda v:(sinc(v-k)+sinc(v+k))/2-sinc(v)*sinc(k)
 gk=[withk(v) for v in L];sj=[sinc(v) for v in L]
 m=[k*(sinc(v-k)+sinc(v+k))/(4*s) for v in L]
 al=[(1-th)*I(F(1,3))*(1-F(1,n*n)) for n in ns]
 num=[-80865,8026,22226,-28783,20987,-7007,-6072,13482,-13617,7915,210,-6956,9639,-7590,2171,4000]
 u=[F(x,10**7) for x in num]
 base=2*sum(x*y for x,y in zip(u,m))-sum(x*x/y for x,y in zip(u,al))
 cov=[v*trig(v/2)/(k*s) for v in L]
 H=[]
 for i,wi in enumerate(L):
    row=[]
    for j,wj in enumerate(L):
       dif=I(0) if i==j else wi-wj
       gij=(sinc(dif)+sinc(wi+wj))/2-sj[i]*sj[j]
       w=(gij-cov[j]*gk[i])/(wj*wj-k*k)
       row.append((gij+k*k*w)/(th*rho))
    H.append(row)
 for i in range(len(u)):
    for j in range(len(u)):
       assert max(H[i][j].l,H[j][i].l)<=min(H[i][j].h,H[j][i].h)
 T=base-sum(u[i]*H[i][j]*u[j] for i in range(len(u)) for j in range(len(u)))
 M=2/(1-r-T/2)
 assert F('0.00096178531487')<T.l<T.h<F('0.00096178531488')
 assert F('2.3624662246')<M.l<M.h<F('2.3624662247')
 assert d.h<(1-r-T/2).l
 # p_*(y) = b_*(y)-A_e^{-1} sum u_j f_j, an exact finite cosine sum.
 freqs=[k]+L
 cf=[k/(2*s)+sum(u[j]*k*k*cov[j]/((L[j]*L[j]-k*k)*th*rho) for j in range(len(u)))]
 cf.extend([-u[j]*L[j]*L[j]/((L[j]*L[j]-k*k)*th*rho) for j in range(len(u))])
 ell=1-d
 sq=I(0);over=I(0)
 for i,x in enumerate(freqs):
    for j,y in enumerate(freqs):
       dif=I(0) if i==j else x-y
       add=x+y
       gij=(sinc(dif)+sinc(add))/2
       hij=ell*(sinc(ell*dif)*trig(add*d/2,True)+sinc(ell*add)*trig(dif*d/2,True))/2
       sq+=cf[i]*cf[j]*gij
       over+=cf[i]*cf[j]*hij
 def moment(ww,ix):
    return sum(c*(sinc(I(0) if i==ix else x-ww)+sinc(x+ww))/2 for i,(x,c) in enumerate(zip(freqs,cf)))
 p1=moment(pi/d,-1);qj=[moment(x,i+1) for i,x in enumerate(L)];uis=[u[i]/al[i] for i in range(len(u))]
 R2=(d/2)*(sq-2*over)-p1*p1+sum(v*v-2*v*q for v,q in zip(uis,qj))
 assert R2.l>0
 Cinv=1/(th*rho*(1-k*k/(4*pi*pi)));Qmax=1/al[0]+d*Cinv
 lo=T+R2/Qmax;hi=T+(1-th)*I(F(1,3))*R2
 mf=2/(1-r-lo/2);mx=2/(1-r-hi/2)
 assert d.h<(1-r-lo/2).l
 assert F('.00089297915912')<R2.l<=R2.h<F('.00089297915913')
 assert F('.00100855013021')<lo.l and hi.h<F('.00121181565108')
 assert F('2.36253147789')<mf.l<=mf.h<F('2.36253147790')
 assert mx.h<F('2.36281514638')
 print('Certified full odd spectral relaxation: 0.00100855013021 < T_infinity < 0.00121181565108')
 print('Entire residual: 0.00089297915912 < R^2 < 0.00089297915913; 289 shifted Gram products')
 print('Method-output floor: 2.36253147789 < M21 < 2.36253147790. Arithmetic bounds unchanged.')
if __name__=='__main__':main()
