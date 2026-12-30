"""Section 76: deterministic finite diagnostics, standard-library Python 3."""
import cmath
import math
from collections import Counter

count = Counter()
pi = math.pi
p, a = 0.3, 0.7
lo, hi, h = 1/16, 1/4, 1/32  # normalized slow phase: t/(4T)
w0, w1 = 1/128, 1/64
D = 0.

def ck(k, cond):
    if not cond:
        raise AssertionError(k)
    count[k] += 1

def sinc(x):
    return math.sin(x)/x if x else 1.

def chi(m):
    # Unit-height plateau formed by box(hi-lo+h) * normalized box(h).
    width = hi-lo+h
    return width*sinc(pi*m*width)*sinc(pi*m*h)*cmath.exp(-1j*pi*m*(lo+hi))

def U(m):
    # Average autocorrelation of a circle interval over widths [w0,w1].
    if not m:
        return (w1*w1+w0*w1+w0*w0)/3
    avg = .5-(math.sin(2*pi*m*w1)-math.sin(2*pi*m*w0))/(4*pi*m*(w1-w0))
    return avg/(pi*m)**2

C = math.ceil(2/(pi*(w1-w0)))
# For |m|>C: U_m >= 1/(4 pi^2 m^2), |chi_m| <= 1/(pi^2 h m^2).
D = 1.01*max([8/h]+[2*abs(chi(m))/U(m) for m in range(C+1)])
def lift(d,m):
    return 2*(d*chi(m)).real + D*abs(d)*U(m)

def dcoef(n,v):
    # Exclude original cos term. Coefficient of cos^(j+1) from binomial expansion.
    terms=[]
    for j in range(1,38):
        k=j+1+n
        if k%2==0 and 0<=k//2<=j+1:
            terms.append(p*(1j*v)**j/math.factorial(j)*math.comb(j+1,k//2)/2**(j+1))
    return sum(terms)

def phase(theta,v):
    c=math.cos(theta)
    return p*c*cmath.exp(1j*v*c)

def uval(x):
    # The *function* value at normalized circle coordinate x.
    d=abs(x-round(x))
    return (max(w1-d,0)**2-max(w0-d,0)**2)/(2*(w1-w0))

def chival(x):
    x=x%1
    return max(0.,min(1.,(x-(lo-h))/h,(hi+h-x)/h))

def excess(r):
    return 2*math.sinh(r/2)/r-1 if r else 0.

for m in range(-101,102):
    for j in range(9):
        t=cmath.exp(2j*pi*j/9)
        ck("nonnegative lifted masses", lift(t,m)>=0)
    # Independent quadrature of the real-space repair and the cutoff
    grid=16384
    U_num=0j; chi_num=0j
    for j in range(grid):
        x=(j+.5)/grid
        q=cmath.exp(-2j*pi*m*x)
        U_num+=q*uval(x); chi_num+=q*chival(x)
    ck("Fourier coefficient quadrature",abs(U_num/grid-U(m))<1e-8 and abs(chi_num/grid-chi(m))<3e-7)

for v in [0.00055,-0.00028]:
    for L in [2,3,5]:
        dc={n:dcoef(n,v) for n in range(-L,L+1)}
        for j in range(41):
            theta=j*.37
            approx=p*math.cos(theta)+sum(d*cmath.exp(1j*n*theta) for n,d in dc.items())
            ck("physical truncation",abs(phase(theta,v)-approx)<=p*math.exp(abs(v))*abs(v)**L/math.factorial(L)+2e-15)
        for M in [18,61,124]:
            entries=[(n,m,lift(d,m)) for n,d in dc.items() for m in range(-M,M+1)]
            for T in [510.,4200.]:
                eps=pi/(2*T); R=a*L+1
                atoms=[(-a,p/2),(a,p/2)]+[(n*a+m*eps,z) for n,m,z in entries]
                mass=1-sum(w for s,w in atoms)
                # Take original atomless reservoir uniform on [-1.4,1.4].
                J0=p*(math.cosh(a/2)-1)+(1-p)*excess(1.4)
                J=J0-sum(w*(math.cosh(s/2)-1) for s,w in atoms)
                ck("strict slacks and support",mass>.5 and J>.04 and all(abs(s)<=R for s,w in atoms))
                left,right=0.,5.
                for k in range(70):
                    mid=(left+right)/2
                    if excess(mid)*mass<J: left=mid
                    else: right=mid
                r=(left+right)/2
                ck("exact mass/cosh fill", 0.8<r<min(2.,R) and abs(sum(w*math.cosh(s/2) for s,w in atoms)+mass*(1+excess(r))-(1+J0))<1e-13)
                # Tail of omitted auxiliaries: V_d has sum D |d| U(0) (U(0) in physical circle).
                tail=max(0.,sum(D*abs(d)*uval(0.) for d in dc.values())-sum(z for n,m,z in entries))
                for j in range(23):
                    t=T*(.25+.75*j/22)
                    g=sum(w*cmath.exp(1j*s*t) for s,w in atoms)+mass*sinc(r*t)
                    z=p*math.cos(a*t)+sum(w*cmath.exp(1j*n*a*t)*cmath.exp(1j*m*eps*t) for n,m,w in entries)+mass*sinc(r*t)
                    ck("physical detuning factorization",abs(g-z)<4e-14)
                    budget=tail+p*math.exp(abs(v))*abs(v)**L/math.factorial(L)+mass/(r*t)
                    ck("whole arc error including diffuse fill", abs(g-phase(a*t,v))<=budget+2e-14)

# Direct Stieltjes integration by parts fixture: counted multiplicities, not distinct zeros.
points=[.3, .7, .7, 1.2, 1.6, 2.8, 3.09, 3.09]
for w in [.07,.3,1.1,2.4,4.7,11.]:
    for phase0 in [-.7,.1,1.6]:
        f=lambda t: math.sin(w*t+phase0)
        edges=[0]+points+[4.]
        ans=len(points)*f(4.)-sum(j*(f(y)-f(x)) for j,(x,y) in enumerate(zip(edges,edges[1:])))
        ck("Stieltjes multiplicity and endpoints",abs(ans-sum(f(x) for x in points))<2e-14)

# Genuine first 20 positive ordinates (rounded fixtures); no claim about asymptotic constants.
zs=(14.134725,21.022040,25.010858,30.424876,32.935062,37.586178,40.918719,43.327073,48.005151,49.773832,52.970321,56.446248,59.347044,60.831779,65.112544,67.079811,69.546402,72.067158,75.704691,77.144840)
for j,T in enumerate(zs,1):
    use=[t for t in zs[:j] if t>T/4]
    ck("genuine ordinate finite prefix and dyadic arc", len(use)>=math.ceil(.70*j) and all(lo<=(pi*t/(2*T))/(2*pi)<=hi+2e-16 for t in use) and all(t in use for t in zs[:j] if t>T/2))
print("Section 76 independent finite diagnostics")
for k,v in sorted(count.items()): print(f"{k}: {v}")
print("Total:", sum(count.values()))
print("No empirical test substitutes for Selberg's theorem or the strip estimate.")
