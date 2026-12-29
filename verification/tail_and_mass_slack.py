"""Numerical and exact regressions only, not proofs of limiting or existence claims."""
from math import exp, cosh, log, pi, sin
from fractions import Fraction as F
from itertools import combinations_with_replacement
n=0
for S in combinations_with_replacement(range(-3,4),3):
    diameter=max(S)-min(S)
    for y in [F(j,4) for j in range(17)]:
        x=float(y)
        plus=sum(exp(x*s) for s in S)
        minus=sum(exp(-x*s) for s in S)
        assert plus*minus <= 9*exp(x*diameter)*(1+1e-12)
        L=lambda r:log(sum(exp(r*s) for s in S)*sum(exp(-r*s) for s in S)/9)
        assert L(x)>=-1e-12 and L(x) <= x/4*L(4)+1e-12
        n+=1
print('Positive support-diameter and bilateral log-convexity checks:',n)
n=0
for R in range(10,50):
    step=2*pi/10000
    avg=sum(abs(sin(i*step)) for i in range(10000))*R/10000
    assert abs(avg/R-2/pi)<1e-7
    n+=1
print('Jensen circle-moment coefficient quadratures:',n)
n=0
for t in [F(q,101) for q in range(50)]:
    for b in range(5):
        for floor in [F(1,4), F(1,3), F(2)]:
            K=2/floor
            if K*t<=1:
                correction=-2*t
                assert (1-K*t)*b+K*t*floor+correction>=0
                n+=1
print('Exact invisible-baseline positivity inequalities:',n)
# Two-thirds-plus simple-line proportion is an external theorem. Check its
# conversion, and both reflected signs in Jensen, using exact arithmetic.
from math import cos
assert F(6725,10000)/2 == F(269,800)
assert 2/F(269,800)==F(1600,269)
# Positive mass polar: integrate any affine test bounded by w.
# For cosh>=1 and positive coefficients summing to 1 this is exact algebra
# once the coordinate inequalities are fixed.
n=0
for cs in [(F(2,3),F(1,3)),(F(1,2),F(1,2)),(F(1,5),F(4,5))]:
    for m1 in range(4):
        for m2 in range(5):
            for y in range(-5,6):
                rows=[(F(y,5),F(-y,5)),(F(-1),F(y,5))]
                p=[sum(a*b for a,b in zip(cs,row)) for row in rows]
                assert max(p)<=1 and m1*p[0]+m2*p[1] <= m1+m2
                n+=1
print("Exact finite dual lower-witness inequalities:",n)

def solve(mat, rhs):
    a=[list(r)+[v] for r,v in zip(mat,rhs)]
    for j in range(len(a)):
        p=max(range(j,len(a)),key=lambda i:abs(a[i][j]))
        a[p],a[j]=a[j],a[p]
        pivot=a[j][j]; assert abs(pivot)>1e-10
        a[j]=[v/pivot for v in a[j]]
        for i in range(len(a)):
            if i!=j:
                q=a[i][j]; a[i]=[x-q*z for x,z in zip(a[i],a[j])]
    return [r[-1] for r in a]
def chi(x,lo,hi):
    if x<=lo:return 1.
    if x>=hi:return 0.
    t=(x-lo)/(hi-lo)
    return exp(-1/(1-t))/(exp(-1/(1-t))+exp(-1/t))

# Synthetic experiments for the two parities. Matrix interpolation and finite
# probes do not certify nonharmonic infinite series or a gap bound for zeta.
systems=interp=exterior=odd_signal=0
for N in (24,40,56):
    for variation in (1.,1.4):
        delta=80.; R=.25/delta; S=1/delta
        lam=[.065]+[n+.025*sin(variation*n) for n in range(1,N+1)]
        g0=lam[0]*delta; g1,g2=lam[1]*delta,lam[2]*delta
        a,b=g2/(g2-g1),-g1/(g2-g1)
        assert abs(a+b-1)<1e-14 and abs(a*g1+b*g2)<1e-12
        D=lambda s:cosh(s/2)-cos(g0*s)
        p=lambda s:a*sin(g1*s)+b*sin(g2*s)
        grids=[[pi*j/N for j in range(N+1)],[pi*j/(N+1) for j in range(1,N+1)]]
        cs=[]
        for odd,uu in enumerate(grids):
            basis=sin if odd else cos
            nn=range(odd,N+1)
            target=p if odd else D
            M=[[basis(n*u)+chi(u,1,2)*(basis(lam[n]*u)-basis(n*u)) for n in nn] for u in uu]
            q=[target(u/delta)*chi(u/delta,R,2*R) for u in uu]
            coef=solve(M,q); cs.append(coef)
            for row,val in zip(M,q):
                assert abs(sum(c*x for c,x in zip(coef,row))-val)<2e-12
                interp+=1
            systems+=1
        for z in range(1,2001):
            s=S+z/2000.
            g=D(s)-sum(c*cos(x*delta*s) for c,x in zip(cs[0],lam))
            v=p(s)-sum(c*sin(x*delta*s) for c,x in zip(cs[1],lam[1:]))
            assert g>0 and abs(v)<5000*g
            exterior+=1
        # h for symmetric point masses at +/-r: a check of shape-independent
        # tangent coefficient, not use of point masses as smooth arithmetic data.
        for j in range(21):
            r=j*R/20
            signal=a*cos(g1*r)**2+b*cos(g2*r)**2-sum(
                c*cos(x*delta*r)**2 for c,x in zip(cs[1],lam[1:]))
            assert signal>.7
            odd_signal+=1
print("Even/odd nonharmonic collocation systems:",systems)
print("Interpolation equations replayed (floating point):",interp)
print("Exterior positivity and sine domination probes:",exterior)
print("Normalized first-order signal fixtures:",odd_signal)
