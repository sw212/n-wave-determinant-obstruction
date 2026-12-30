"""Rigorous interval certificate and diagnostics for the two-active-tone branch.
Python 3 standard library only. Integer endpoints in units of 10^-30.
Taylor series certify the moments on each frequency mesh; grid points alone
would not certify a continuous frequency interval.
"""
from functools import lru_cache
from collections import Counter
Q=10**30
def unit(x):
    st=str(x); sign=-1 if st.startswith('-') else 1; st=st.lstrip('-')
    a,_,b=st.partition('.')
    assert len(b)<=30
    return sign*(int(a or '0')*Q+int((b+'0'*30)[:30]))
class B:
    def __init__(self,l,h=None):
        self.l=l;self.h=l if h is None else h
        assert self.l<=self.h
    def __add__(a,b):
        b=pt(b);return B(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __neg__(a):return B(-a.h,-a.l)
    def __sub__(a,b):return a+(-pt(b))
    def __rsub__(a,b):return pt(b)+(-a)
    def __mul__(a,b):
        b=pt(b); t=(a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h);return B(min(t)//Q,-((-max(t))//Q))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=pt(b);assert b.l*b.h>0
        return a*B((Q*Q)//b.h,-((-Q*Q)//b.l))
    def __repr__(a):return '[%.10f, %.10f]'%(a.l/Q,a.h/Q)
def pt(t):return t if isinstance(t,B) else B(unit(t))
def box(l,h):return B(unit(l),unit(h))
def pos(x):return x.l>0
def neg(x):return x.h<0
def small(x,v):return max(abs(x.l),abs(x.h))<unit(v)
@lru_cache(None)
def val(x,k,imag):
    # int_0^1 (it)^k exp(i*x*t) dt with real (sinc) or imaginary (h) part.
    signx=-1 if x<0 else 1;X=abs(x); assert X<=22*Q and k>=0
    lo=hi=Q; l=h=0; N=122
    for n in range(N+1):
        m=(k+n)%4
        if m%2==imag:
            sign=(1 if m<2 else -1)*(signx if n%2 else 1)
            t=lo//(k+n+1); u=-((-hi)//(k+n+1))
            if sign>0:l+=t;h+=u
            else:l-=u;h-=t
        d=Q*(n+1)
        lo=lo*X//d;hi=-((-hi*X)//d)
    # Integrated complex exponential remainder <= |x|^(N+1)/(N+1)!.
    return B(l-hi,h+hi)
def f(x,k,imag):
    x=pt(x);m=(x.l+x.h)//2;d=max(m-x.l,x.h-m)
    t=val(m,k,imag); err=(d+k+1)//(k+2) # mean-value bound 1/(k+2)
    return B(t.l-err,t.h+err)
s=lambda x,k=0:f(x,k,0)
h=lambda x,k=0:f(x,k,1)
a=box('2.331122370','2.331122371')
assert pos(h(B(a.l),1)) and neg(h(B(a.h),1))
A=h(a);b=a*2
p=A+box('-.0012','.000001')
q=box('0','.0018')
z=a+box('-.004','.000001')
L=b+box('0','.01')
d=L-z
S=s(d); S1=s(d,1); S2=s(d,2); M=h(z,2)-q*S2
H=1-S*S+p*S1*S1/M
qp=(h(L,1)-p*S1+q*S1*S-p*q*S1*S2/M)/H
zp=(-S1*qp-q*S2)/M
pp=-S*qp-q*S1
def inside(x,l,h):return x.l>unit(l) and x.h<unit(h)
assert neg(M) and pos(H)
assert inside(qp,'0','.18') and inside(zp,'-.4','0') and inside(pp,'-.12','0')
print('Certified differential ranges:', 'q\' =',qp,'z\' =',zp,'p\' =',pp)
# For y<=-16, compare yR to 1-cos(a)cos(y-a).
# |y/(y-z)|<=1, |y/(y-z)-1|<=z/(16+z). sin is 1-Lipschitz.
c=1-a*A; assert neg(c)
tail=1+c-pt('.0012')-pt('.0018')-A*pt('.004')-A*(a+pt('.000001'))/(16+a-pt('.004'))
assert pos(tail)
print('Certified lower bound on y times residual at y <= -16: > %.6f'%(tail.l/Q))
# Direct interval coverage in y combined with the whole parameter rectangle.
# Dependency of p and q need not be used. Max mesh width 0.001.
areas=[('-16','1.4',0,-1),('1.4','2.9',2,-1),('2.9','4.2',0,-1),('4.2','4.68',1,1)]
counts=Counter()
for low,high,k,sign in areas:
    left=unit(low);top=unit(high);step=unit('.001'); ext=None
    while left<top:
        right=min(left+step,top);Y=B(left,right)
        R=h(Y,k)-p*s(Y-z,k)-q*s(Y-L,k)
        w=R.h if sign<0 else R.l
        if not (w*sign>0): raise AssertionError((str(Y),k,str(R)))
        ext=w if ext is None else (max(ext,w) if sign<0 else min(ext,w))
        counts['frequency interval boxes']+=1
        left=right
    print('Frequency enclosure [%s,%s], R derivative %d, %s %.9f'%(low,high,k,'<' if sign<0 else '>',ext/Q))
# Coefficients at the exact bifurcation (no fitting data used).
s0=s(a); g=-s(a,1); rho=h(b,1)+A*g; j=h(a,2)
H0=1-s0*s0+A*g*g/j; gain=rho*rho/H0
assert inside(gain,'.00515993','.00515995')
assert inside(rho/H0,'.10680565','.10680568')
assert inside(g*rho/(j*H0),'-.15498002','-.15497997')
print('Right-hand quadratic gain:',gain)
print('Number of certified frequency boxes:',sum(counts.values()))

# Independent replay: no interval-moment routine enters this diagnostic.
# Direct composite Simpson integration of the defining Hilbert-space moments
# and a sign bisection for the stationary frequency at three caps.
import cmath
from math import sin,cos,tan
def bisect(fun,l,r):
    assert fun(l)*fun(r)<0
    for _ in range(60):
        m=(l+r)/2
        if fun(l)*fun(m)>0:l=m
        else:r=m
    return (l+r)/2
alpha=bisect(lambda v:tan(v/2)-v,2.3,2.4)
def sinc(v):return sin(v)/v if v else 1.
def hh(v):return (1-cos(v))/v if v else 0.
def ds(v):return (cos(v)-sinc(v))/v
def dh(v):return (sin(v)-hh(v))/v
for delta in (.0001,.005,.01):
    cap=2*alpha+delta
    def weights(z):
        d=cap-z;u=sinc(d);q=(hh(cap)-u*hh(z))/(1-u*u)
        return hh(z)-u*q,q
    zz=bisect(lambda z:dh(z)+weights(z)[1]*ds(cap-z),alpha-.004,alpha+.000001)
    pp,qq=weights(zz)
    hits=[0.0]*4
    for j in range(1025):
        x=j/1024; w=(1 if j in (0,1024) else 4 if j%2 else 2)/3072
        e=cmath.exp(1j*zz*x);v=cmath.exp(1j*cap*x)
        res=1j-pp*e-qq*v
        for n,basis in enumerate([e,1j*x*e,v,res]):hits[n]+=w*(res*basis.conjugate()).real
    assert max(map(abs,hits[:3]))<2e-11
    assert abs(hits[-1]-(1-pp*hh(zz)-qq*hh(cap)))<2e-11
    assert pp>0 and qq>0 and zz<alpha
    print('Independent Simpson inner products and squared loss pass at delta',delta)
