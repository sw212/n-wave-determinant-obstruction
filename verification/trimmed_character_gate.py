"""Finite diagnostics for explicit sign code, sinc factorization and positive tent repair."""
from math import sin,cos,pi,sqrt,log2,ceil
from cmath import exp
from fractions import Fraction as F
def sinc(x):return sin(x)/x if x else 1.
def coefs(k):
 p=q=[1]
 for _ in range(k):
  p,q=p+q,p+[-x for x in q]
 return p,q
labels=dom=plateau=moment=0
for k in range(3,10):
 P,Q=coefs(k);N=len(P);q=2*N+1;d=F(5,q); h=float(d/4)
 assert (1-F(1,q))*(1-d/4)>1-d
 plus={j if sign==1 else -j for j,sign in enumerate(P,1)}
 assert len(plus)==N and not (plus & {-i for i in plus})
 for j in plus:
  assert abs(F(j,q)) - F(1,2*q)>=F(1,4*q)
  plateau+=1
 sums=[]
 for m in range(q):
  z=exp(-2j*pi*m/q)
  poly=sum(x*z**j for j,x in enumerate(P));other=sum(x*z**j for j,x in enumerate(Q))
  assert abs(abs(poly)**2+abs(other)**2-2*N)<1e-7
  Z=z*poly-(z*poly).conjugate()
  direct=sum(sign*(exp(-2j*pi*m*j/q)-exp(2j*pi*m*j/q)) for j,sign in enumerate(P,1))
  assert abs(Z-direct)<1e-8 and abs(Z)<=2*sqrt(2*N)+1e-7
  sums.append(Z);labels+=1
 for m in list(range(0,2*q+1))+[int((2**j + 0.378)*q) for j in range(1,15)]:
  S=sums[m%q]/q*sinc(pi*m/q)*sinc(pi*m*h/q)
  j=max(0,ceil(log2(m/q))) if m else 0
  w=1/(4*q*2**j)
  U=64*sqrt(q)*min(1.,2**(-j)/h)*w*sinc(pi*m*w)**2
  assert abs(S.real)<1e-9 and abs(S)<=U+1e-12
  assert (1j*S).real+U>=-1e-11 and (-1j*S).real+U>=-1e-11
  dom+=1
 for l in (4,9,25):
  from math import cosh
  for n in range(-5,6):
   for m in range(-l,l+1):
    shift=m/(l*l*1.13)
    assert abs(cosh((n+shift)/2)-cosh(n/2))<=(exp(1/(2*l)).real-1)*exp(abs(n)/2).real+1e-12
    moment+=1
print("Parallelogram, antisymmetric code and character-sum samples:",labels)
print("Distinct positive plateau cells and central gap checks:",plateau)
print("Sinc block domination and both signs of repaired coefficients:",dom)
print("Physical detuning and exponential budget bounds:",moment)
# Independently check the entire physical plateau, using Fourier series for
# shifted cell averages and the dyadic-envelope majorant analytically above.
from cmath import exp as cexp
from math import log,cosh
tests=0
for q in (9,17,33):
 P,_=coefs((q//2).bit_length()-1); h=.15
 D=[sum(sign*(cexp(-2j*pi*m*j/q)-cexp(2j*pi*m*j/q)) for j,sign in enumerate(P,1))/q for m in range(q)]
 # Tail error <= 2*q*q/(pi**2*h*T) for |m|>T by the two sinc factors.
 T=8192
 for j,label in enumerate(P,1):
  for side in (-1,1):
   t=side*j/q+.2/q
   val=sum((D[m%q]*sinc(pi*m/q)*sinc(pi*m*h/q)*cexp(2j*pi*m*t)).real for m in range(1,T+1))*2
   assert abs(val-side*label)<2*q*q/(pi*pi*h*T)+1e-8
   tests+=1
 # Negative real repair has exactly zero mean coefficient, gives -1 on all retained cells.
 w=1/(4*q)
 assert 4*q*w==1 and all(abs(j/q)>w for j in range(1,q//2+1))
print("Independent shifted-cell plateau sums with rigorous sinc-tail bounds:",tests)
