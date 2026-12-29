"""Finite numerical fixtures, not interval proofs or a GRH/zero counter.
Standard library only. All asserted inequalities are reported at coarse tolerance."""
from math import cosh, exp, expm1, fsum, gamma, isqrt, log, log1p, pi, sqrt, tanh

def simpson(fn, end, n=12000):
    h=end/n
    return h/3*fsum((1 if j in (0,n) else 4 if j%2 else 2)*fn(j*h)
                     for j in range(n+1))

roots=[(.5,1),(1.25,2),(4.75,3),(11.,1)]
for B in (1.25,2.,3.):
    k=pi/(4*B); z2=sum(r/g**2 for g,r in roots)
    H=sum(-2*r*log(tanh(k*g)) for g,r in roots)
    D=sum(r*(1/tanh(k*g)**2-tanh(k*g)**2) for g,r in roots)
    def boundary(x,m):
        z=x+1j*B
        return log(3)+m*log(abs(z))+fsum(r*log(abs(1-z*z/g**2)) for g,r in roots)
    def p(x): return 1/(2*B*cosh(2*k*x))
    def pdd(x): return 4*k*k*p(x)*(1-2/cosh(2*k*x)**2)
    for m in (0,2,4):
        base=2*simpson(lambda x:p(x)*boundary(x,m),120.)
        sec=2*simpson(lambda x:pdd(x)*boundary(x,m),120.)
        assert abs(base-(log(3)-m*log(k)+H))<2e-10
        assert abs(sec-2*(-z2+m*k*k/3+D*k*k))<2e-10
print("Strip boundary value and second derivative: 3 widths x 3 central orders; residuals below 2e-10.")

def regupper(a,x):
    # Incomplete gamma series below a+1; continued fraction above.
    if x==0: return 1.0
    f=exp(-x+a*log(x))/gamma(a)
    if x<a+1:
        s=term=1/a
        for j in range(1,200):
            term*=x/(a+j);s+=term
            if abs(term)<2e-17*abs(s):break
        return 1-f*s
    b=x+1-a;c=1e300;d=1/b;h=d
    for j in range(1,300):
        an=-j*(j-a);b+=2;d=1/(an*d+b);c=b+an/c
        fac=d*c;h*=fac
        if abs(fac-1)<5e-16:break
    return f*h

def hz(x):
    # Euler--Maclaurin Hurwitz zeta at s=1/2, continued past its pole.
    s=.5;N=32;y=N+x
    z=fsum(1/sqrt(x+j) for j in range(N))-2*sqrt(y)+.5/sqrt(y)
    cf=(1/12,-1/720,1/30240,-1/1209600,1/47900160)
    for r,b in enumerate(cf,1):
        rise=1.
        for j in range(2*r-1):rise*=s+j
        z+=b*rise*y**(-s-2*r+1)
    return z

def sign(q,n):
    v=pow(n%q,(q-1)//2,q)
    return 0 if v==0 else 1 if v==1 else -1

for q in (3,7,11,23,31,47,71,103):
    direct=fsum(sign(q,a)*hz(a/q) for a in range(1,q+1))/sqrt(q)
    afe=2*fsum(sign(q,n)*regupper(.75,pi*n*n/q)/sqrt(n)
               for n in range(1,10*isqrt(q)+31))
    assert abs(afe-direct)<2e-11
    if q%8==7:
        assert all(sign(q,j*j)==sign(q,2*j*j)==1 for j in range(1,q))
print("Odd prime-conductor central values: incomplete-gamma and independent Hurwitz evaluations agree at 8 primes within 2e-11.")
print("Square and twice-square signs in the dyadic-moment proof checked at 6 primes congruent to 7 mod 8.")
# Finite extremely low ordinates: separate geometric term and weighted sum;
# k_B-k_C is regular at zero even when k_B and k_C diverge separately.
for B,C in ((.2,2.),(1.,3.),(4.,1.5)):
    k,l=pi/(4*B),pi/(4*C)
    for t in (1e-20,1e-9):
        a,b=tanh(k*t),tanh(l*t)
        assert abs(log(b/a)-log(B/C))<1e-13
        assert abs((1/a**2-a*a)/(1/b**2-b*b)/(B/C)**2-1)<1e-13
print("Cross-width regularization at small positive ordinates: 6 fixtures including a subcritical strip.")
print("Finite floating-point regressions only: not certified Dirichlet zeros, prime asymptotics or a GRH test.")

