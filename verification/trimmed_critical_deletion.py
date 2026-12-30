"""Section 77. Independent finite identities and stress fixtures; not an asymptotic proof."""
from collections import Counter
from cmath import exp
from math import cos, sin, cosh, sinh, pi, sqrt, fsum
from random import Random
c=Counter()
def check(k, ok):
    if not ok: raise ArithmeticError(k)
    c[k]+=1
def sinc(x):return sin(x)/x if x else 1.
def dft(x,n):
    return sum(z*exp(-2j*pi*n*j/len(x)) for j,z in enumerate(x))/len(x)
def w(y):
    if abs(y)<1e-4: return .5+1j*y/6-y*y/24
    return .5*sinc(y/2)**2+1j*(y-sin(y))/y**2
rand=Random(771029); N=4096
for rep in range(72):
    n=rand.randrange(-4,5); T=rand.uniform(1,30); a=rand.uniform(.3,2.)
    f=[(n*a+rand.uniform(-4,4)/T,rand.random()) for _ in range(5)]
    Z=sum(t for s,t in f)
    for sign in (-1,1):
        yz=[(T*(s-n*a)+2*pi*sign,t/Z) for s,t in f]
        q=sum(m*w(y).real for y,m in yz)
        mid=sum(sum(m*(1-x)*cos(y*x) for y,m in yz) for x in ((j+.5)/512 for j in range(512)))/512
        check("positive-shift endpoint integrals vs quadrature", q>=0 and abs(q-mid)<4e-6)
        check("target resonance has opposite real sign",abs(w(sign*2*pi)-sign*1j/(2*pi))<1e-15)
p=.47;a=.8
for v in [-.5,-.05,-.001,.001,.05,.5]:
    F=[p*cos(2*pi*j/N)*exp(1j*v*cos(2*pi*j/N)) for j in range(N)]
    C=dft(F,0)
    check("zero mode bounds and parity", abs(C.real)<1e-14 and abs(C.imag-p*v/2)<=p*abs(v)**3/16+1e-14)
    for n in [-4,-2,0,2,4]:
        cn=dft(F,n);sign=1 if cn.imag>=0 else -1
        # Integral on aT=2pi*k. Off-harmonic bias bounded explicitly, not necessarily zero.
        k=17
        q=sum(dft(F,j)*w(2*pi*(sign+k*(j-n))) for j in range(-10,11))
        raw=sum((1-(j+.5)/N)*exp(2j*pi*(sign-n*k)*(j+.5)/N)*p*cos(2*pi*k*(j+.5)/N)*exp(1j*v*cos(2*pi*k*(j+.5)/N)) for j in range(N))/N
        check("frequency-tagged complex integral",abs(q-raw)<3e-6)
for d in [1/2**k for k in range(2,13)]:
    r=d/8; width=.25-d/4+r; delta_phase=lambda m:pi*m*d/64
    for m in [*range(0,125),254,511,1021,4001,16001,60013]:
        y=d*m; L=delta_phase(m)
        # 0.5*(1-cos(3L)*sinc(L)) is the exact mean sin^2 on [L,2L].
        J=(.5*(1-cos(3*L)*sinc(L))/(pi*y)**2 if m else 7/(3*64**2))
        chi=width*sinc(pi*m*width)*sinc(pi*m*r)*exp(-1j*pi*m*(.25+d/4))
        check("explicit autocorrelation floor",J*(1+y*y)>=1e-4)
        check("scaled cutoff bound",abs(chi)*(1+y*y)<=2)
        for arg in [0.,1.4,pi,5.1]:
            check("positive phase carrier coefficients",2*(exp(1j*arg)*chi).real+65536*J>=0)
    x=d/4;chi0=max(0,min(1,(0-(x-r))/r,(.25+r)/r))
    check("exact carrier mass from evaluation at zero", chi0==0 and 65536/d**2*(3*d/128)==1536/d)
s0=1-p; j0=s0*(sinh(1)-1)
for v in [2**-k for k in [24,26,28,30]]:
    K=2**18; d=K*v
    weighted=p*exp(a/2).real*(exp(abs(v)*exp(a/2).real).real-1)
    cost=exp(.5).real*1536/d*weighted
    check("both budget reserves stay strictly positive",cost<min(s0,j0)/2 and 0<2*d<1)
    m=s0-cost;J=j0-cost;lo,hi=0.,5.
    for _ in range(65):
        r=(lo+hi)/2
        if 2*sinh(r/2)/r-1<J/m:lo=r
        else:hi=r
    check("bounded uniform fill exact excess moment",1<hi<3 and abs(m*(2*sinh(hi/2)/hi-1)-J)<1e-14)
for rep in range(50):
    e=[rand.random()*2 for i in range(89)]
    for k in [1,22,44,75,89]:
        loss=sum(e)/89;best=sorted(e)[:k]; d=1-k/89
        rms=sqrt(fsum(x*x for x in best)/k)
        check("retained-count RMS rounding bound",rms>=max(0,loss-2*d)/(1-d)-1e-12)
print("Section 77: one-sided full-prefix and critical deletion audit")
for k,n in sorted(c.items()):print(f"{k}: {n}")
print("Total:",sum(c.values()))
