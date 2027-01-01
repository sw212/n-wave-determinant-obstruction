#!/usr/bin/env python3
"""Exact rational certificates for the triple correction. Grid probes are diagnostic."""
from fractions import Fraction as R
from math import factorial
import mpmath as mp
# Machin identity pi=16 atan(1/5)-4 atan(1/239), alternating bounds.
def atan_s(x,n):return sum(((-1)**j*x**(2*j+1)/R(2*j+1) for j in range(n+1)),R(0))
pl=16*atan_s(R(1,5),5)-4*atan_s(R(1,239),6)
pu=16*atan_s(R(1,5),6)-4*atan_s(R(1,239),5)
assert R('3.14')<pl<pu<R('3.1416')
s=lambda n:sum(((-1)**j*R(1,2)**j/factorial(2*j+1) for j in range(n+1)),R(0))
v=lambda n:sum(((-1)**j*R(1,2)**j/factorial(2*j) for j in range(n+1)),R(0))
kl=s(3)/v(4);ku=s(4)/v(3)
assert R('1.208')<kl<ku<R(40,33)
K=R('1.65');assert 2/R(40,33)==K
Q=R(13,20000);D=R(91,5);fs=R('.026');assert Q<fs**2
assert sum(((-1)**j*R(3,2)**(2*j)/factorial(2*j) for j in range(4)),R(0))>R('.07')>fs
assert 2*pu+2*ku/(2*pl)<R('6.67')
assert 4*pu+2*ku/(4*pl)<R('12.77')
v1=R('1.208')/R('6.67');v1=2*(v1-v1**3/3)
v2=2*R(40,33)/(4*R('3.14'))
assert v1>R('.358') and v2<R('.194')
assert 2*R('.358')-R('.194')==R('.522')
assert D*fs/K < R('.29')
eps=R('1.02');assert eps-eps**3*R('.29')**2/6>1
gain=2*eps/K
assert gain*D*fs<R('.586') and 6*R('3.14')>D+R('.586')
assert R('6.67')+R('.586')<R('7.26')
assert gain*R('7.26')*fs<R('.234') and R('6.67')+gain*R('7.26')*fs<R('6.91')
assert R('12.77')+R('.586')<R('13.36')
assert gain*R('13.36')*fs<R('.430') and R('12.77')+gain*R('13.36')*fs<R('13.2')
assert 8*R('3.14')-R('.860')>D
assert 6*R('3.14')+R('.358')-R('.234')-R('.430')>D
assert 4*R('3.14')-R('.468')>R('6.91')
assert gain**2*(2*R('6.91')**2+R('13.2')**2)*Q<R('.522')**2
assert R(13,100)-2/D>R(1,50)
assert R(13,100)*2*pu<R('.82')
assert 2*pu*Q/50<R('.0001')
assert (3-R('1.31')+R('.0001'))/2<R('.8451')
assert R(9)/(9*R('1.02')+4*R('.34'))>R('.85')
print("PASS exact Machin/Taylor enclosures, triple concentration and weighted additive-root contradiction, and density constants.")
# Verify pair inclusion accounting for every consecutive-triple collection through 11 sites.
import itertools
ncase=0
for n in range(3,12):
 for mask in itertools.product((0,1),repeat=n-2):
  counts={}
  for i,on in enumerate(mask):
   if on:
    for a,b in itertools.combinations(range(i,i+3),2):counts[(a,b)]=counts.get((a,b),0)+1
  assert max(counts.values(),default=0)<=2
  ncase+=1
print(f"PASS {ncase} exact consecutive-triple incidence masks.")
# Diagnostic grid in the triangle x,y>=0, x+y<=D.
mp.mp.dps=35
c=mp.sqrt(2);k=c*mp.tan(c/2);KK=2/k
f=lambda z: KK*(z*mp.sin(z/2)-k*mp.cos(z/2))/(z*z-2)
grid=180; nodes=[mp.mpf(91)/5*i/grid for i in range(grid+1)]; vals=[f(t)**2 for t in nodes]
mi=min(vals[i]+vals[j]+vals[i+j] for i in range(grid+1) for j in range(grid+1-i))
assert mi>mp.mpf(13)/20000
print(f"PASS {(grid+1)*(grid+2)//2} grid diagnostics (not the certificate); grid minimum {mp.nstr(mi,12)}.")
lam=mp.mpf('.5')+mp.cot(1/mp.sqrt(2))/mp.sqrt(2);delta=13*mp.pi/500000
print("Previous upper slope",mp.nstr(4/(3-lam),23))
print("Improved upper slope",mp.nstr(4/(3-lam+delta),23))

# Independent global interval and ownership certificate
from fractions import Fraction as R
from math import factorial
# Independent certificate: globally enclose the transform on every interval of
# length 1/200 on [0,91/5]. Pairwise sums of bin indices cover all possible x+y.
# Absolute derivative bound follows from int b=1, b>=0, |v|<=1/2.
Z=10**22; h=R(1,200); n=3640
def ceildiv(x,y):return -((-x)//y)
def sincos(x,odd):
    # directed scaled absolute terms for Taylor series, signs applied after rounding
    a=x.numerator; b=x.denominator
    L=a*Z//b if odd else Z; U=ceildiv(a*Z,b) if odd else Z
    lo=0; hi=0
    for j in range(32):
        if j%2==0: lo+=L;hi+=U
        else:lo-=U;hi-=L
        den=b*b*(2*j+odd+1)*(2*j+odd+2)
        L=L*a*a//den;U=ceildiv(U*a*a,den)
    # First omitted absolute term suffices since terms decrease from here.
    assert a*a < b*b*(65+odd)*(66+odd)
    return R(lo-U,Z),R(hi+U,Z)
def kbound():
    v=R(1,2)
    s=lambda j:sum(((-v)**i/factorial(2*i+1) for i in range(j+1)),R(0))
    c=lambda j:sum(((-v)**i/factorial(2*i) for i in range(j+1)),R(0))
    return s(9)/c(10),s(10)/c(9)
km,kp=kbound()
q=[]
scale=10**9
for i in range(n):
    l=i*h;u=l+h;t=(l+u)/2
    if u<=3:
        # positivity of cosine under the defining positive probability b
        bound=R(7,100)
    else:
        sm,sp=sincos(t/2,1);cm,cp=sincos(t/2,0)
        z=[2*(t*s/k-c)/(t*t-2) for s in (sm,sp) for c in (cm,cp) for k in (km,kp)]
        bound=max(R(0),min(z),-max(z))-h/4
        bound=max(R(0),bound)
    v=bound*bound*scale;q.append(v.numerator//v.denominator)
# All closed cells are covered incl endpoints; x+y=d uses final cell.
q.append(q[-1])
q.append(q[-1])
dij=[min(q[i:i+2]) for i in range(n+1)]
best=10**30; cases=0
for i in range(n):
    for j in range(i,min(n-1,n-i)+1):
        m=q[i]+q[j]+dij[i+j];best=min(best,m);cases+=1
assert best>=650000
print(f"PASS independent interval lower bound {best}/10^9 on q(x)+q(y)+q(x+y); {n} closed cells and {cases} admissible unordered cell pairs. No spacings omitted.")
# Independent closed-label accounting incl multiplicity at selected sites:
# every non-close unordered pair has two orders and carries m_i*m_j copies.
from itertools import product,combinations
tested=0
for M in range(3,9):
    for mult in product((1,2),repeat=M):
        for parity in range(3):
            use=[i for i in range(M-2) if i%3!=parity]
            used={}
            for i in use:
                for u,v in combinations([i,i+1,i+2],2):
                    used[u,v]=used.get((u,v),0)+1
            assert all(cnt<=2*mult[u]*mult[v] for (u,v),cnt in used.items())
            tested+=1
print(f"PASS {tested} independent multiplicity-weighted triple ownership tests.")
