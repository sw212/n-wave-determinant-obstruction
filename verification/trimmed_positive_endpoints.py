"""Independent finite analogues: exhaustive inversion-orbit selection, full projection and spike positivity."""
from itertools import combinations
from math import pi, cos, sin, sqrt
from cmath import exp
n=8; data=[.2+1j*.1,.1-.5j,-.9+1.2j,.7+1j*.3]
ct=0
for k in range(1,n+1):
    Y=sorted([z.imag**2 for z in data]*2)
    def best(A):
        return 2*sum(z.imag**2 for i,z in enumerate(data) if i in A and i+4 in A)
    v=min(best(set(A)) for A in combinations(range(n),k))
    assert abs(v-sum(Y[:max(0,2*k-n)]))<1e-10
    ct+=1
print("Finite Hermitian orbit optima, all cardinalities:",ct)
# Positive coefficient repair for a finite signed polynomial, using a triangular bump
a=sqrt(2)/49 # arc as fraction of full circle; bump supported on |theta| <= 2 pi a
def U(n):return a*a if n==0 else (sin(pi*n*a)/(pi*n))**2
coeff={-6:-.6,-5:.3,-1:.9,0:-1.4,3:-.2}
D=max(-c/U(n) for n,c in coeff.items())+1
M=1500
w={n:coeff.get(n,0)+D*U(n) for n in range(-M,M+1)}
assert min(w.values())>=0
for t in (0.4,1.,1.5,2.9,-2.5):
    s=sum(v*exp(1j*n*t) for n,v in w.items())
    P=sum(v*exp(1j*n*t) for n,v in coeff.items())
    assert abs(s-P)<=2*D/(pi*pi*M)
print("Triangle-kernel spike: nonnegative weights and exterior approximation verified")
for z in (.05,.15,.3):
    N=4096
    real3=sum(cos(2*pi*j/N)*cos(z*cos(2*pi*j/N))*cos(6*pi*j/N) for j in range(N))/N
    assert abs(real3+z*z/16)<=z**4/24
    assert real3<0
print("Strict full-sampling jump examples:",3)
# Average autocorrelations: finite lower bound sample and Hermitian coefficient repair.
from math import sinh,cosh
w0,w1=.02,.04
def Ubar(m):
    if m==0:return (w1**3-w0**3)/(3*(w1-w0))
    return (.5-(sin(2*pi*m*w1)-sin(2*pi*m*w0))/(4*pi*m*(w1-w0)))/(pi*m)**2
assert min((1+m*m)*Ubar(m) for m in range(10001))>0.0009
# Residual exact budgets algebra; independently check monotonic atomless completion.
for mass,H in ((.5,.51),(.3,1.),(.7,5.)):
    l=0.;r=20.
    for i in range(80):
        t=(l+r)/2
        if mass*sinh(t)/t<H:l=t
        else:r=t
    assert abs(mass*sinh(r)/r-H)<2e-14
print("Averaged spike spectral lower-bound probes: 10001; cosh completions: 3")
# Independent exact lower bound on arbitrary inversion-paired finite data,
# including nonsymmetric Hermitian competitors, ties and nonoptimal selections.
from fractions import Fraction as F
rows = [(1,2,-1,3),(-3,1,2,0),(0,2,2,-1),(0,0,-1,2),(3,-3,1,2)]
ys=sorted([b*b for a,b,h,k in rows]*2)
ww=[(F(h-a)**2+F(k-b)**2) for a,b,h,k in rows]+[(F(h-a)**2+F(-k-b)**2) for a,b,h,k in rows]
n=2*len(rows); tests=0
for k in range(1,n+1):
    for A in combinations(range(n),k):
        assert sum(ww[i] for i in A)>=sum(ys[:max(0,2*k-n)])
        tests+=1
print("Independent exact trimmed lower-bound subset checks:", tests)
# Exact leading coefficients via random-walk convolution, not a zeta sample.
from math import comb, factorial
for order in range(9):
    co=[F(comb(order+1,j),2**(order+1)*factorial(order)) for j in range(order+2)]
    assert sum(co)==F(1,factorial(order))
    if order==2: assert -co[-1]==-F(1,16)
print("Exact exponential Fourier Taylor normalizations: 9")
