"""Finite diagnostics for the candidate cap crossover theorem. Standard Python.
No zeta tables, optimization packages, or hidden numerical input."""
from collections import Counter
from fractions import Fraction as Q
import cmath as cm
import math as m
from random import Random
r=Random(801226); counts=Counter()
def ck(label,value):
    if not value: raise AssertionError(label)
    counts[label]+=1
def sinc(x):return m.sin(x)/x if x else 1.
def h(x):return 2*m.sin(.5*x)**2/x if x else 0.
def residual(z,y):return h(y)-h(z)*sinc(y-z)
def g(t):return t*m.sin(t)-(1-m.cos(t))
lo,hi=2.,2.8
for i in range(60):
    mid=(lo+hi)/2
    if g(mid)>0:lo=mid
    else:hi=mid
a=(lo+hi)/2
# Independent rational bracketing, with Taylor remainders bounded by
# |x|^(n+1)/(n+1)! for either sine or cosine Taylor polynomial.
def enclosed_sign(x):
    S=sum((-1)**k*x**(2*k+1)/m.factorial(2*k+1) for k in range(12))
    C=sum((-1)**k*x**(2*k)/m.factorial(2*k) for k in range(13))
    z=x*S-1+C
    e=x*x**24/m.factorial(24)+x**25/m.factorial(25)
    return z-e,z+e
al=Q(2331122370,10**9);ah=Q(2331122371,10**9)
ck('alpha enclosed by rational Taylor signs',enclosed_sign(al)[0]>0>enclosed_sign(ah)[1])
for k in range(40):
    z=a*(k+1)/40
    for _ in range(40):
        y=r.uniform(-250,z)
        ck('one finite tone satisfies all sampled polar inequalities',residual(z,y)<1e-14)
    for _ in range(24):
        y=z*r.random()
        ck('endpoint optimum against interior positive competitors',residual(z,y)<1e-14)
for _ in range(480):
    y=r.uniform(a+1e-7,2*a-1e-7);t=y-a
    rr=1-m.cos(a)*m.cos(t)-(1-m.cos(a))*sinc(t)
    ck('residual identity across the exact plateau',abs(y*residual(a,y)-rr)<2e-15 and rr<=2e-14)
ck('breakpoint at exactly twice the universal frequency',abs(residual(a,2*a))<5e-16)
for _ in range(120):
    cap=r.uniform(2*a+.0003,18);y=(2*a+min(cap,a+m.pi))/2
    gain=residual(a,y);eps=gain
    atom=h(a);base=1-atom**2
    two=1+atom**2+eps**2+2*eps*atom*sinc(y-a)-2*atom*h(a)-2*eps*h(y)
    ck('second atom strictly beats the global best one atom',gain>0 and two<base and abs(base-two-gain*gain)<5e-16)
# Slow-limit moving cap: exact finite-height spectral Gram against its unshifted
# limiting five-carrier cost. Physical edge lives at 2a+lambda_T/T, not at 2a.
def kernel(t):return cm.exp(.5j*t)*sinc(.5*t)
def energy(at):return sum((a*b.conjugate()*kernel(s-t)).real for s,a in at for t,b in at)
for _ in range(160):
    T=r.uniform(1e6,2e6); A=r.uniform(.5,1.5);l=r.uniform(-8,8);dl=r.uniform(-1,1)*T**(-.6)
    cap=2*A+(l+dl)/T
    target={-2:.03j,-1:.25,0:.06j,1:.25,2:.03j}
    bags={n:[(0.,-c)] for n,c in target.items()}
    actual={n:[(0.,-c)] for n,c in target.items()}
    for n in target:
        for j in range(3):
            y=(l-j*.8 if n==2 else -l+j*1.1 if n==-2 else r.uniform(-5,5))
            Y=y+(dl if n==2 else -dl if n==-2 else 0.)
            mass=r.uniform(.004,.023);bags[n].append((y,mass));actual[n].append((Y,mass))
            ck('translated boundary profile respects moving physical cap',abs(n*A+Y/T)<=cap+1e-15)
    split=sum(energy(v) for v in bags.values())
    tdat=[(n*A*T+y,z) for n,v in actual.items() for y,z in v]
    ck('physical cap lift recovers finite slow Gram',abs(energy(tdat)-split)<.0001)
# Triangle-window mass control uses positive measures; an arbitrary complex sum
# would not obey this bound. Check mixed narrow lines and separated cells.
for _ in range(215):
    L=r.uniform(1,100);masses=[r.random()*.15 for i in range(20)]
    ys=[L+r.randrange(15)+r.random() for j in masses]
    bins=Counter()
    for y,p in zip(ys,masses):bins[m.floor(y-L)]+=p
    tri=sum(p*q*.5*sinc(.5*(y-z))**2 for p,y in zip(masses,ys) for q,z in zip(masses,ys))
    G=energy(list(zip(ys,masses)))
    ck('tail Fejer local square mass and norm bounds',(1-m.cos(1))*sum(q*q for q in bins.values())<=tri+1e-12 and tri<=G+1e-12)
    gain=(sum(h(y)*w for y,w in zip(ys,masses)))**2/G
    ck('arbitrary positive tail profile obeys the gain upper bound',gain<=4/(1-m.cos(1))*(1/L+1/L**2))
for L in [1,4,10,26,50,100,500,5000]:
    k=int(m.ceil((L/m.pi-1)/2));y0=(2*k+1)*m.pi
    n=8192
    partial=sum(4/(y0+j*2*m.pi)**2 for j in range(n))
    low=partial+2/(m.pi*(y0+2*m.pi*n))
    high=partial+2/(m.pi*(y0+2*m.pi*n))+4/(y0+2*m.pi*n)**2
    ck('orthogonal odd-frequency tail gain lower certificate',low>2/(m.pi*(L+2*m.pi)) and low<=high)
print('alpha ≈ %.12f; two-tone onset at 2 alpha ≈ %.12f'%(a,2*a))
print('exact one-tone plateau distance ≈ %.12f'%m.sqrt(1-h(a)**2))
for label,n in sorted(counts.items()):print(f'{label}: {n}')
print('Total:',sum(counts.values()))
# Additional independent verification. Direct midpoint quadrature measures the
# real Hilbert correlations, rather than calling the analytic Gram kernel.
audit=Counter()
def check2(label,b):
    if not b: raise AssertionError(label)
    audit[label]+=1
for z in [a/3, a*.9, a]:
    for y in [-12.37,-2*m.pi,-.2,0,z*.43,z,1.63*a,2*a,2*a+.13]:
        n=4096
        val=sum((1j-h(z)*cm.exp(1j*z*(j+.5)/n)).real* m.cos(y*(j+.5)/n)
                +(1j-h(z)*cm.exp(1j*z*(j+.5)/n)).imag*m.sin(y*(j+.5)/n) for j in range(n))/n
        err=(y*y+h(z)*(y-z)**2)/(24*n*n)
        check2('direct quadrature residual with midpoint curvature bound',abs(val-residual(z,y))<=err+1e-13)
for y in [2*a+t for t in (1e-4,.001,.04,.2)]:
    A=h(a);B=residual(a,y);rho=sinc(y-a)
    # Both amplitudes are optimized by inverting the exact 2x2 Gram.
    t=B/(1-rho*rho);w=A-rho*t
    E=1+w*w+t*t+2*rho*w*t-2*(w*h(a)+t*h(y))
    check2('positive two-tone reweighting verifies stronger gain',w>0 and t>0 and abs(1-A*A-E-B*B/(1-rho*rho))<1e-15)
for beta in [-6,-.5,0,.7,3]:
    for n in [-2,2]:
        A=1.1;T=2**14; d=.007
        offsets=[beta,beta-.8,beta-3.1] if n==2 else [-beta,-beta+.8,-beta+3.1]
        masses=[.075,.035,.01]
        lift=[n*A+(y+(d if n==2 else -d))/T for y in offsets]
        cap=2*A+(beta+d)/T
        G=lambda y:m.cosh(y/2)-1
        # Exact fitted mass and prescribed moment, not just conservation of count.
        p0=sum(masses); j0=sum(w*G(y) for w,y in zip(masses,lift))
        H1,H2=G(.25),G(1.75); J=.2
        w2=(J-j0-(1-p0)*H1)/(H2-H1); w1=1-p0-w2
        check2('edge profile exact residual moment and support',w1>0 and w2>0 and max(abs(y) for y in lift)<=cap+1e-14 and abs(j0+w1*H1+w2*H2-J)<1e-15 and abs(w1+w2+p0-1)<1e-15)
for k,n in sorted(audit.items()):print(f'{k}: {n}')
print('Additional audit checks:',sum(audit.values()))
print('Combined checks:',sum(audit.values())+sum(counts.values()))
