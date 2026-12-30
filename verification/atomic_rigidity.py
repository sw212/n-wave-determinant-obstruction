"""Finite regression checks for the all-time theorem; not zeta computations."""
import cmath, math
from collections import defaultdict
from itertools import product
def conv(a,b):
    v=defaultdict(complex)
    for x,p in a.items():
        for y,q in b.items():v[x+y]+=p*q
    return v
def ft(v,s):
    return sum(c*cmath.exp(1j*k*s) for k,c in v.items())
runs=0
for p,q,u in product((.1,.5),(.1,.17),(-3.,.15,2*math.pi)):
    b={0:p,1:q,-1:q}
    d=dict(b); acc=defaultdict(complex); wt=1.
    for j in range(46):
        for k,c in d.items():acc[k]+=wt*c
        d=conv(d,b); wt*=1j*u/(j+1)
    for s in (0,.05,.43,1.15,2.4):
        h=ft(b,s)
        assert abs(ft(acc,s)-h*cmath.exp(1j*u*h))<1e-12
        assert abs(ft(acc,s)-ft(acc,-s))<1e-12
        runs+=1
    # The transformed nonconstant atomic h cannot be Hermitian at all s.
    assert max(abs(ft(acc,s)-ft(acc,-s).conjugate()) for s in (0,.23,.7,1.3,2.2))>1e-4
print('Atomic convolution-exponential series / evenness checks:',runs)

# On a unit interval, N distinct real strip Blaschke zeros force uniform
# suppression: separation of the zeros within that interval is irrelevant.
m=0
for a,N in product((.35,.5,1.25),(5,15,45)):
    delta=math.tanh(math.pi/(4*a))
    for k in range(11):
        x=k/10
        v=math.prod(math.tanh(math.pi*(x-((j+.4)/N)**2)/(4*a)) for j in range(N))
        assert abs(v)<=delta**N+1e-15
        m+=1
print('Uniform strip suppression on rich intervals, finite fixtures:',m)
"""Finite examples only, not proofs of interval estimates or exact positivity on the actual zeros."""
from fractions import Fraction as Q
from itertools import product
from math import comb, cos, pi, sin

# Exact recurrence reconstitution without inverses of root differences;
# includes repeated roots, representing collision on the sampling grid.
cases=0
for roots in product((Q(-1),Q(0),Q(1,2),Q(1),Q(3,2)), repeat=3):
    roots=(*roots,Q(1))
    m=len(roots)
    p=[Q(1)]
    for rho in roots:
        z=[Q(0)]*(len(p)+1)
        for k,a in enumerate(p): z[k]+=a; z[k+1]-=rho*a
        p=z
    vals=[sum((-1)**j*(j+1)*r**i for j,r in enumerate(roots)) for i in range(5*m+1)]
    q=[sum(p[j]*vals[i-j] for j in range(i+1)) for i in range(m)]
    inv=[Q(1)]
    for i in range(1,len(vals)):
        inv.append(-sum(p[j]*inv[i-j] for j in range(1,min(m,i)+1)))
    H=max([Q(1)]+[abs(r) for r in roots])
    for i,v in enumerate(vals):
        assert sum(q[j]*inv[i-j] for j in range(min(m-1,i)+1))==v
        assert abs(inv[i]) <= comb(i+m-1,m-1)*H**i
    cases+=1
print('Exact finite exponential recurrences, including coinciding roots:',cases)

# Frequency separation controls the continuous Gram test independently
# of maximum sampled height; this is NOT a finite zeta-ordinate table.
count=0
for nodes in [(0,1,3,41,99),(0,1000,1000.5,1060),(0,13.1,27.95,610.33),(0,.25,.75,1)]:
    f=sorted(nodes+tuple(-x for x in nodes if x))
    d=min(b-a for a,b in zip(f,f[1:]))
    S=10/d
    off=lambda a,b:(sin(S*(a-b)/2)/(S*(a-b)/2))**2
    for a in f:
        val=sum(off(a,b) for b in f if b!=a)
        assert val <= 8*(pi**2/6)/(S*d)**2 < .5
        count+=1
print('Separated-frequency triangular Gram row tests:',count)

# Independent clustered fits: Decimal arithmetic, analytic moments of the
# normalized compact C2 bump 35/32 (1-s^2)^3, |s|<=1. The data are
# synthetic; small residuals of these examples are not existence proofs.
from decimal import Decimal as D, localcontext
def trig(x, odd=False):
    t = x if odd else D(1)
    res, j = t, int(odd)
    for _ in range(180):
        j += 2
        t *= -x*x/D(j*(j-1))
        res += t
        if abs(t)<D('1e-115'): break
    return res
def bh(x):
    t, res = D(1), D(1)
    for j in range(2,220,2):
        t *= -x*x/D(j*(j-1))
        a = t*105/D((j+1)*(j+3)*(j+5)*(j+7))
        res += a
        if abs(a)<D('1e-115'): break
    return res
def solve(mat, rhs):
    n = len(rhs)
    a = [row[:]+[rhs[i]] for i,row in enumerate(mat)]
    for i in range(n):
        k=max(range(i,n), key=lambda j:abs(a[j][i]))
        a[k],a[i]=a[i],a[k]
        assert a[i][i]
        pivot=a[i][i]
        a[i]=[v/pivot for v in a[i]]
        for j in range(n):
            if j!=i:
                v=a[j][i]
                a[j]=[b-v*c for b,c in zip(a[j],a[i])]
    return [row[-1] for row in a]
with localcontext() as ctx:
    ctx.prec=124
    count=0
    for gap, sign in product(('1e-5','1e-9','1e-13'),(-1,1)):
        fs=[D('3.1')+k*D(gap) for k in range(3)]
        edges=[-D('.5')+(D(k)/8)**2 for k in range(9)]
        mat=[[D(0)]*8 for _ in range(8)]
        rhs=[D(0)]*8
        for j,(l,r) in enumerate(zip(edges,edges[1:])):
            mat[0][j]=r-l
            mat[1][j]=(r/2).exp()-(-r/2).exp()-(l/2).exp()+(-l/2).exp()
            for k,x in enumerate(fs):
                mat[2+2*k][j]=(trig(x*r,True)-trig(x*l,True))/x
                mat[3+2*k][j]=(trig(x*l)-trig(x*r))/x
        for k,x in enumerate(fs):
            y=bh(x)
            phase=sign*D('1e-17')*y
            rhs[2+2*k]=y*(trig(phase)-1)
            rhs[3+2*k]=y*trig(phase,True)
        w=solve(mat,rhs)
        assert max(map(abs,w)) < D(35)/64*(1-D('.25'))**3
        assert max(abs(sum(v*z for v,z in zip(row,w))-d)
                   for row,d in zip(mat,rhs)) < D('1e-95')
        count+=1
    print('Clustered synthetic fits (through 1e-13 spacing), positive margin and residual < 1e-95:',count)
