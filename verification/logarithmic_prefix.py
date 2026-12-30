"""Section 78 independent finite diagnostics. Height limits are proved analytically."""
from collections import Counter
import cmath as C
import math as M
from random import Random
r=Random(120301); count=Counter()
def ck(key,test):
    if not test: raise AssertionError(key)
    count[key]+=1
# Positive quadrature, no complex integral or special-function library required.
N=4096
def kernel(H,T,y):
    D=M.log(T/H);return sum(C.exp(1j*y*H*M.exp(D*(j+.5)/N)) for j in range(N))/N
for H,T in [(10,20),(10,100),(15,400),(50,1000),(10,3000)]:
    D=M.log(T/H)
    for j in range(28):
        z=(-1)**j*10**r.uniform(-3.2,2)/T;q=kernel(H,T,z)
        ck('sign, ray, modulus and off-band bounds',abs(q)<=1+1e-12 and D*q.real>=-2-1e-5 and abs(q.imag)*D<=3+1e-5 and abs(q)*D*H*abs(z)<=2.001)
        pivot=min(1.,max(0.,M.log(1/(H*abs(z)))/D))
        ck('log-scale interpolation including moving detuning',abs(q-pivot)*D<4.01)
# Independent binomial/Taylor convolution vs direct Fourier quadrature.
def cs(n,v,p):
    val=0j
    for k in range(28):
        d=k+1
        if abs(n)<=d and (d-n)%2==0:
            val+=p*(1j*v)**k/M.factorial(k)*M.comb(d,(d-n)//2)*.5**d
    return val
def orbit(theta,v,p):return p*M.cos(theta)*C.exp(1j*v*M.cos(theta))
for a,p,radius in [(.4,.2,.6),(.9,.48,1.1),(1.6,.72,1.9)]:
    q=256
    for v in [-.12,-.025,-.003,.003,.025,.12]:
        z={n:cs(n,v,p) for n in range(-14,15)}
        for n in z:
            f=sum(orbit(2*M.pi*j/q,v,p)*C.exp(-2j*M.pi*n*j/q) for j in range(q))/q
            ck('analytic coefficient and independent DFT', abs(z[n]-f)<5e-14)
        for R in [3*a-1e-5,3*a,3*a+1e-5,8*a]:
            ts={n:max(0,z[n].real) if abs(n*a)<=R else 0 for n in z}
            E=sum(abs(ts[n]-z[n])**2 for n in z)
            ck('fractional and included cap edges',ts[3]==(max(0,z[3].real) if R>=abs(3*a) else 0))
            ck('small-time cubic RMS control',abs(M.sqrt(E)-p*abs(v)*M.sqrt(3/8))<.2*abs(v)**3)
            m=1-sum(ts.values()); J=p*(M.cosh(a/2)-1)+(1-p)*(M.sinh(radius/2)/(radius/2)-1)-sum(t*(M.cosh(n*a/2)-1) for n,t in ts.items())
            ck('strict residual budgets',m>0 and J>0)
            lo=0;hi=R
            for _ in range(52):
                x=(lo+hi)/2
                if m*(M.sinh(x/2)/(x/2)-1)<J:lo=x
                else:hi=x
            ck('exact radial fill inside support',0<hi<R and abs(m*(M.sinh(hi/2)/(hi/2)-1)-J)<2e-15)
            for _ in range(30):
                cand={n:.03*r.random() if abs(n*a)<=R else 0 for n in ts}
                ck('variational ray projection',sum(abs(cand[n]-z[n])**2 for n in ts)>=E-1e-15)
# Check finite harmonic Gram test for an endpoint measure varying with the height.
for T in [70,150,500,1300]:
    Nq=2500;D=M.log(T/10);xs=[10*M.exp(D*(j+.5)/Nq) for j in range(Nq)]
    for trial in range(12):
        a=.33; modes=list(range(-2,3))
        masses=[r.random() for j in range(7)]; sm=sum(masses);masses=[m/sm for m in masses]
        ss=[r.choice(modes)*a+r.uniform(-4,4)/T**r.uniform(.1,.98) for _ in masses]
        residual=[sum(m*C.exp(1j*s*t) for m,s in zip(masses,ss))-orbit(a*t,.09,.43) for t in xs]
        Q=sum(abs(y)**2 for y in residual)/Nq
        G={k:sum(C.exp(1j*k*a*t) for t in xs)/Nq for k in range(-4,5)}
        upper=max(sum(abs(G[n-m]) for m in modes) for n in modes)
        coeff=[sum(v*C.exp(-1j*n*a*t) for v,t in zip(residual,xs))/Nq for n in modes]
        ck('finite Gram/Bessel certificate on moving endpoints',sum(abs(v)**2 for v in coeff)<=Q*upper+1e-13)
print('Section 78: logarithmic all-ordinate full-prefix audit')
for k,n in sorted(count.items()):print(f'{k}: {n}')
print('Total:',sum(count.values()))
