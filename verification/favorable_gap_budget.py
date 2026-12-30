#!/usr/bin/env python3
"""Deterministic diagnostics for the exponential gap budget. Not an optimizer."""
from math import sin,cos,cosh,sqrt,exp,pi,log,ceil,floor
from fractions import Fraction as Q
from random import Random
from cmath import exp as cexp
from math import comb,factorial
rng=Random(861826)
def sinc(x):return sin(x)/x if x else 1.
def wave(h,u):
    a=.5-1/h
    return (cos(a*sqrt(u*u-h*h)) if abs(u)>=h else cosh(a*sqrt(h*h-u*u)))*sinc(u/h)
# Different time-domain formula from the sphere-window derivative.
# d/da [a B_{a,h}] = cos(a sqrt(u^2-h^2)).  With x=av,
# derivative of a * integral_[0,1] I0(ha*sqrt(1-v*v))*cos(uav) dv.
def i01(z):
    term=1.;s0=1.;s1=0.
    for k in range(1,181):
        term*=(z/(2*k))**2
        s0+=term
        if z:s1+=2*k*term/z
        if term<=1e-19*s0:break
    return s0,s1
def simp(f,l,r,n):
    w=(r-l)/n
    return w/3*(f(l)+f(r)+sum((2 if i%2==0 else 4)*f(l+i*w) for i in range(1,n)))
n1=n2=n3=0
for h in [4.,6.,9.,16.,29.,46.]:
    a=.5-1/h
    for frac in [-1.4,-1.,-.75,0.,.22,.85,.999999,1.,1.000001,1.4]:
        u=h*frac
        def der(v):
            z=h*a*sqrt(max(0.,1-v*v));S,T=i01(z);k=u*a*v
            return (S+z*T)*cos(k)-k*S*sin(k)
        val=sinc(u/h)*simp(der,0,1,4096)
        assert abs(val-wave(h,u))<=2e-8*max(1.,abs(val),wave(h,0)*1e-4)
        n1+=1
    area=simp(lambda r:wave(h,r)**2,0,sqrt(h),512)*2
    assert area> .02*exp(h)*sqrt(h)
    for k in range(200):
        r=h*(1+10**rng.uniform(-8.,3.));sq=wave(h,r)**2
        assert sq<=min(1.,h**2/r**2)*(1+1e-12)
        n2+=1
print(f'Cosine/sinc window: {n1} differentiated sphere-transform integrals, six central e^h sqrt(h) mass bounds and {n2} exterior estimates.')
# Disjoint variable-width intervals and nonnegative piecewise constant f.
# Analytic integral of W against a cell. Compare to the dyadic proof at
# sampled interior points by direct dyadic averages.
def prim(y,c,h):return h*(y-c)/(h+abs(y-c))
def weight(l,r,c,h):return prim(r,c,h)-prim(l,c,h)
def integ(f,l,r):
    return sum(f[k]*max(0,min(r,k+1)-max(l,k)) for k in range(len(f)))
n4=n5=0
for case in range(10):
    N=90
    f=[rng.choice([0,0,0,rng.random(),3*rng.random()]) for k in range(N)]
    xs=[(-10.,2.5),(-5.,1.25),(2.,5.),(12.,3.),(24.,8.),(46.,11.),(70.,6.),(88.,9.),(105.,3.)]
    spans=sorted((c-h,c+h) for c,h in xs); assert all(v<=w for (_,v),(w,_) in zip(spans,spans[1:]))
    energy=sum(z*z for z in f)
    total=0
    for c,h in xs:
        fw=sum(z*weight(k,k+1,c,h) for k,z in enumerate(f))
        total+=fw*fw/h
        for frac in [-.99,-.45,0,.32,.99]:
            x=c+frac*h
            # Each dyadic interval contains x; lower bound for M is enough
            # to check the coefficient estimate since integral is explicit.
            m=max(integ(f,c-(2**j)*h,c+(2**j)*h)/(2**(j+1)*h) for j in range(12))
            assert fw<=10*h*m+1e-12
            n4+=1
    # Ancillary conservative L^2 Bessel bound, not a proof.
    assert total<=150*energy
    n5+=1
print(f'Disjoint-window maximal estimate: {n4} direct integrated shrinking/widening kernel comparisons, {n5} combined energy tests.')
# Exact integral manipulations: comparing envelope across all positions of
# a unit boundary cell.  Include points at exact spectral endpoints.
n6=0
for h in [Q(4),Q(9,2),Q(7),Q(129,10)]:
    for k in range(-12,13):
        c=Q(3,10)
        vals=[(1+abs(Q(k)+Q(j,7)-c)/h)**-2 for j in range(8)]
        assert max(vals)<= (1+1/h)**2 *min(vals)
        n6+=1
print(f'Boundary-cell transfer: {n6} rational translated cell extrema tests; endpoint masses included in the argument.')

#!/usr/bin/env python3
"""Check the exact moment cancellations and exterior sum estimates, not optimal fits."""
from fractions import Fraction as F
from math import comb,log,ceil,pi,sqrt
from random import Random
rng=Random(861827)
# Use normalized grid units in the Cauchy identities. Alternating binomial
# differences annihilate all polynomials of degree <p; then verify the
# barycentric sum equals the residual representation for arbitrary complex
# coefficient combinations of these local vectors.
nc=nt=0
for p in range(1,12):
    D=32; z=F(3*D,2)
    for shift in range(0,5):
        coords=[D+shift+j for j in range(p+1)]
        signs=[F((-1)**j*comb(p,j)) for j in range(p+1)]
        assert all(sum(s*(c-z)**k for c,s in zip(coords,signs))==0 for k in range(p))
        for y in [F(-1,7),F(-1),F(-26),F(-829,2)]:
            a=sum(s/(y-c) for c,s in zip(coords,signs))
            b=sum(s*((c-z)/(y-z))**p/(y-c) for c,s in zip(coords,signs))
            assert a==b
            assert a*a<=F(1,9**p)*sum(s*s for s in signs)*sum(1/(y-c)**2 for c in coords)
            nc+=1
# Actual angular grid. Compare exact discrete sums and their continuous
# integral/cardinality majorants both sides of a translated interval.
for n in [0,1,2,7,16,39,180]:
    for shift in [0.,.01,.77,2.3]:
        X=13.41+shift; L=2+2*pi*(n+.27); T=X+L
        centers=[2*pi*j for j in range(ceil((X+1)/(2*pi)),int((T-1)/(2*pi))+1)]
        for z,ds in [(X,[c-X for c in centers]),(T,[T-c for c in centers])]:
            for r in [0.,.001,.11,.9,1.1,10.2,1000.]:
                s=sum(1/(r+d)**2 for d in ds)
                assert s<=1/(1+r)**2+1/(2*pi*(1+r))+1.e-13
                nt+=1
            assert sum(1/d for d in ds)<=1+log(1+L)/(2*pi)+1.e-13
        K=len(centers); m=1+int(log(L)/log(2))
        for ds in [[c-X for c in centers],[T-c for c in centers]]:
            assert len({int(log(d)/log(2)) for d in ds})<=m
        assert K>=(L-2)/(2*pi)-1-1.e-13
print(f'Geometric-remainder identity and square evaluation bound: {nc} exact rational binomial-kernel tests (orders 1–11).')
print(f'Exterior envelope: {nt} actual angular-grid checks, plus boundary-cell integral and dyadic group counts on 28 translated intervals.')

# Independent finite-dimensional audit: impose the *two* dyadic systems and
# interior off-grid zeros, then obtain the projected-evaluation norm directly.
# Rescale the true angular grid by 2*pi. A sinc evaluated at y has numerator
# sin(pi*y)/pi; division by this common factor yields a signed Cauchy row.
from math import fsum
def inner(a,b):return fsum(x*y for x,y in zip(a,b))
def project(v,qs):
    v=list(v)
    for _ in range(2):
        for q in qs:
            c=inner(v,q);v=[x-c*y for x,y in zip(v,q)]
    return v
def newrow(qs,v):
    n=sqrt(inner(v,v))
    if n==0:return
    v=project([x/n for x in v],qs);n=sqrt(inner(v,v))
    if n>1e-10:qs.append([x/n for x in v])
trials=0
for p in (1,2,3,4):
  for l in (3.2,7.05):
    r=l+104.39
    grid=list(range(ceil(l+1),int(r-1)+1))
    cons=[]
    for end,sgn in ((l,1),(r,-1)):
        groups={}
        for k,j in enumerate(grid):
            D=2**floor(log((j-end)*sgn,2));groups.setdefault(D,[]).append((k,j))
        for D,inds in groups.items():
            z=end+sgn*1.5*D
            for m in range(p):
                v=[0.]*len(grid)
                for k,j in inds:v[k]=(-1.)**j*((j-z)/D)**m
                newrow(cons,v)
    for y in (l+1.11,l+33.47,r-1.65):
        newrow(cons,[(-1.)**j/(y-j) for j in grid])
    assert 1<len(grid)-len(cons)<=len(grid)-3
    for off in (0.0,.2,3.75,21.,110.5):
      for y in (l-off,r+off):
        v=[(-1.)**j/(y-j) for j in grid]
        d=project(v,cons)
        assert inner(d,d)<=inner(v,v)*9**(-p)+1.e-11
        trials+=1
print(f'Joint two-ended projection audit: {trials} exact-kernel envelope comparisons to roundoff, with three simultaneous interior zero conditions.')
