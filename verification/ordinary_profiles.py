"""Section 79: exact one-sided Gram and polar certificates plus independent diagnostics.
No tables of zeta zeros, external libraries, optimizers or random network inputs."""
from fractions import Fraction as Q
from collections import Counter
import math
import cmath
from random import Random
r = Random(19791226)
hits = Counter()
def check(name, passed):
    assert passed, name
    hits[name] += 1
P = [1000,367,297,266,216,152,62,27,35,12,-73,-162,-144,-61,-59,-126,-161,-88,57,49,-77,-57,-86,-297,-299,-116,-86,-55,44,-30,-175,-184,-117,-78,-127,-221,-216,-134,-98,-127,-164,-158,-117,-113,-192,-229,-388,-862]
QIM = [0,-408,-244,-301,-321,-360,-346,-294,-284,-319,-333,-258,-143,-129,-187,-184,-101,-5,-47,-207,-217,-170,-279,-236,10,53,-15,16,-63,-205,-170,-61,-30,-78,-138,-100,5,32,-18,-52,-37,2,-3,-62,-103,-65,-222,401]
IND = [25,84,144,205,267,329,390,452,514,576,638,701,763,825,887,949,1010,1072,1134,1197,1259,1321,1383,1444,1503]
MILLIS = [763,257,153,109,84,69,58,50,44,40,36,32,30,28,26,24,22,21,19,18,17,16,15,15,13]
# Recompute the *bilateral* autocorrelation by a double sum, not a lag loop.
N=len(P)
lags=[[0,0] for _ in range(2*N+1)]
for j in range(N):
    for k in range(N):
        a,b=P[j],QIM[j]; c,d=P[k],QIM[k]
        lags[N+j-k][0] += a*c+b*d
        lags[N+j-k][1] += b*c-a*d
for j in range(N+1):
    check('integer spline Hermitian pairing',lags[N-j]==[lags[N+j][0],-lags[N+j][1]])
# Composite trapezoid for the mean, composite Simpson for the squared norm:
# use doubled midpoint numerators so all knot arithmetic remains integral.
area=0; norm6=0
for (a,b),(c,d) in zip(lags[N:],lags[N+1:]):
    area-=b+d
    norm6+=a*a+b*b+(a+c)**2+(b+d)**2+c*c+d*d
alpha=Q(area,2*N); norm=Q(norm6,6*N)
dual=alpha*alpha/norm
check('certified lower ratio positive and above threshold',alpha>0 and dual>Q(608,1000)**2)
# For rational frequencies on this circle, use binary powering by squaring,
# computing only the arguments actually needed (and using conjugation for -k).
base=(399,40)
def mul(z,w):return(z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0])
from functools import lru_cache
@lru_cache(None)
def power(t):
    if t<0:
        a,b=power(-t);return a,-b
    if not t:return 1,0
    z=power(t//2);z=mul(z,z)
    return mul(z,base) if t%2 else z
# Full ordered real Gram, splitting diagonal and off-diagonal terms.
m=[Q(w,1000) for w in MILLIS]
S=Q(1)+sum(w*w for w in m); H=Q(0)
for k,w in zip(IND,m):
    ra,im=power(k);D=401**k
    check('selected rational points lie on circle',ra*ra+im*im==D*D)
    H+=2*w*Q(ra-D,D*k)
    for l,z in zip(IND,m):
        if l!=k:
            t=k-l; H+=w*z*Q(power(t)[1],401**abs(t)*t)
def partial(n):return sum(Q(2*(-1)**k,(2*k+1)*20**(2*k+1)) for k in range(n))
bounds=sorted([S+H/partial(9),S+H/partial(10)])
check('positive exact Gram residual and upper threshold',0<bounds[0]<=bounds[1]<Q(616,1000)**2)
print('Independent bounds: %.9f <~ d <~ %.9f; exact outward bounds: 0.608 < d < 0.616.'%(float(dual)**.5,float(bounds[1])**.5))
# Exact product integral on [0,1] via its centered sinc.
def K(t):return cmath.exp(.5j*t)*(math.sin(t/2)/(t/2)) if t else 1
def gram(at):return sum((a*b.conjugate()*K(s-t)).real for s,a in at for t,b in at)
def dot(at,t):return sum(a*K(s-t) for s,a in at)
# Independently integrate an explicit finite residual, bound the integrated norm
# error after deleting cross-carrier terms analytically by 2/|frequency gap|.
for rep in range(92):
    T=r.uniform(700,3000); A=r.uniform(.5,1.3)
    carriers=(-3,-1,0,1,2)
    bands={k:[(0,complex(-r.random(),r.gauss(0,.15)))]+[(r.uniform(-7,7),r.random()*.25) for j in range(4)] for k in carriers}
    full=[(k*A*T+y,z) for k,at in bands.items() for y,z in at]
    off=sum(2*abs(s*t)/abs((k-l)*A*T+u-v) for k in carriers for l in carriers if k!=l for u,s in bands[k] for v,t in bands[l])
    check('ordinary energy: all off-band Gram entries bounded',abs(gram(full)-sum(gram(at) for at in bands.values()))<=off+1e-12)
    for k in carriers:
        test=r.uniform(-4,4)
        bound=sum(2*abs(z)/abs((l-k)*A*T+y-test) for l in carriers if l!=k for y,z in bands[l])
        check('demodulation: same-scale shifts survive',abs(dot(full,k*A*T+test)-dot(bands[k],test))<=bound+2e-12)
# Independent physical two-box recovery: boxes and moments integrated analytically.
def G(s):return 2*math.sinh(s/4)**2
def box(a,b):return 2*(math.sinh(b/2)-math.sinh(a/2))/(b-a)-1
for rep in range(190):
    R=r.uniform(1,3);T=r.uniform(3e2,1e4)
    w0,w1,w2=r.uniform(.1,.3),r.uniform(.01,.1),r.uniform(.01,.1)
    atoms=[(r.uniform(-4,4)/T,w0),(-R+r.uniform(0,4)/T,w1),(R-r.uniform(0,4)/T,w2)]
    J=(w1+w2)*G(R)+.3*(1-w0-w1-w2)*G(R)
    remain=1-sum(w for s,w in atoms); cost=sum(w*G(s) for s,w in atoms)
    L=box(-.02*R,.02*R);U=box(.97*R,.995*R)
    hi=(J-cost-remain*L)/(U-L);lo=remain-hi
    check('edge lifts respect the true cap',max(abs(s) for s,w in atoms)<=R)
    check('diffuse boxes exactly fill both moments',lo>0 and hi>0 and abs(lo+hi+sum(w for _,w in atoms)-1)<1e-14 and abs(cost+hi*U+lo*L-J)<1e-13)
# Asymmetric positive profiles: verify the sign of the improvement flips on reflection.
for t in range(1,150):
    y=.023+t*.191
    h=(1-math.cos(y))/y
    check('one-frequency projection with real nonnegative weights',abs(gram([(0,-1j),(y,h)])-(1-h*h))<2e-13 and h>=0)
    check('reflected frequency has opposite imaginary overlap',abs(K(-y).imag+h)<2e-14)
# Triangular detector all-frequency positivity is an identity; check at non-grid frequencies.
for _ in range(375):
    y=r.uniform(-1100,1100);h=y/N
    raw=sum(complex(a,b)*cmath.exp(-1j*(j-N)*h) for j,(a,b) in enumerate(lags))
    taps=sum(complex(a,b)*cmath.exp(-1j*j*h) for j,(a,b) in enumerate(zip(P,QIM)))
    check('two-sided polar factorization spot checks',abs(raw-abs(taps)**2)<2e-5*max(1,abs(taps)**2))
for name,c in sorted(hits.items()):print(f'{name}: {c}')
print('Total independent checks:',sum(hits.values()))
