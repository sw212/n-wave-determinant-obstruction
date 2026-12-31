"""Fresh finite diagnostics for §§117–119. Python 3 standard library only."""
from math import sin, cos, exp, log, sqrt, pi
import cmath, itertools, random
def sinc(x): return sin(x)/x if x else 1.
def h(x): return (1-cos(x))/x if x else 0.
def hp(x): return (x*sin(x)-1+cos(x))/(x*x) if x else .5
def proj(A):
    s=[A,A+2.3]; c=sinc(2.3); b=[h(x) for x in s]
    trials=[(0.,0.),(max(0.,b[0]),0.),(0.,max(0.,b[1])),((b[0]-c*b[1])/(1-c*c),(b[1]-c*b[0])/(1-c*c))]
    u,v=min((p for p in trials if min(p)>=0),key=lambda p:1-2*(p[0]*b[0]+p[1]*b[1])+p[0]**2+p[1]**2+2*c*p[0]*p[1])
    return 1-2*(u*b[0]+v*b[1])+u*u+v*v+2*c*u*v, -2*(u*hp(s[0])+v*hp(s[1]))
for A in [-6+.17*j for j in range(85)]:
    d,der=proj(A); step=1e-5
    assert abs((proj(A+step)[0]-proj(A-step)[0])/(2*step)-der)<2e-8
print("85 two-tone positive projection derivatives: verified.")
for a,t in itertools.product([.125,1.,3.25,10.],[0.,.25,1.5,8.,23.]):
    z=-1j*a
    assert abs(z/(z+t)-a/(a+1j*t))<1e-13
for v in [-2,-.1,0.,.1,2.]:
    f=lambda z: cmath.exp(1j*v*cmath.log(z))
    raylog=log(abs(f(-1j)))
    assert abs(raylog-v*pi/2)<1e-13
    assert abs(f(2-1j)*f(2+1j).conjugate()-1)<1e-13
print("20 lower-ray transforms and 5 signed log-phase test charts: verified.")
rng=random.Random(2131)
for c in range(36):
    t=sorted(rng.random()*65 for _ in range(55))
    m=[.001+rng.random() for _ in t]
    ncap=[3,9,31,80][c%4]; sigma=[.005,.06,.13,.25][(c//4)%4]
    w=[(1+min(x,ncap))**sigma for x in t]; v=[sqrt(x) for x in w]
    rs,qs,ss,tri=0.,0.,0.,0.
    cells={}
    for x,mm in zip(t,m): cells[int(x)]=cells.get(int(x),0)+mm
    q=sum((1+min(n,ncap))**sigma*M*M for n,M in cells.items())
    for i,j in itertools.product(range(len(t)),repeat=2):
        z=t[i]-t[j]; K=sinc(z); mm=m[i]*m[j]
        rs+=mm*w[j]*K;qs+=mm*v[i]*v[j]*K
        ss+=.5*mm*(v[i]-v[j])**2*K
        tri+=mm*v[i]*v[j]*(.5 if z==0 else 2*(sin(z/2)/z)**2)
    assert abs(rs-qs-ss)<5e-11
    assert qs+1e-11>=tri>=(1-cos(1))*q-1e-11
print("36 positive-spectrum commutators and triangular coercivity comparisons: verified.")
for sigma in [.001,.05,.125,.25]:
    for j,k in itertools.product(range(10),repeat=2):
        d=abs(j-k)
        if d<2: continue
        for x in [2**j-1,2**(j+1)-1.01]:
            for y in [2**k-1,2**(k+1)-1.01]:
                for cap in [3,27,512,2048]:
                    v=lambda t:(1+min(t,cap))**(sigma/2)
                    u,w=v(x),v(y);rel=(u-w)**2*abs(sinc(x-y))/(u*w)
                    bound=10*sigma**2*(d+1)**2*2**(sigma*d/2-max(j,k))
                    assert rel<=bound
print("4608 far-block endpoint/cap/kernel inequalities: verified.")
