"""Independent finite diagnostics for normalized radius/cap argument. Stdlib only."""
from math import factorial, exp, log, sin, cos, pi, ceil, floor, comb, cosh, sinh
from cmath import exp as ce
from fractions import Fraction as F
# Compare positive-sum sidelobe bound to actual complex coefficient and
# independent periodic sampling for moderate n (where DFT remains meaningful).
modes=direct=0
for v in (-3.,-.31,.19,1.,2.125):
 for n in range(2,37):
  A=abs(v)**(n-1)/(2**n*factorial(n-1))
  raw=0j;tail=0
  for j in range(31):
   h=n-1+2*j
   term=(1j*v)**h/factorial(h)*comb(n+2*j,j)*2.**(-n-2*j)
   if j:tail+=abs(term)
   raw+=term
  assert tail<=A*(exp(3*v*v/(4*n))-1)*(1+1e-10)
  if exp(3*v*v/(4*n))-1<=.5:assert abs(raw)>=A/2
  if n<=13:
   N=384
   dft=sum(cos(t)*ce(1j*v*cos(t)-1j*n*t) for t in (2*pi*j/N for j in range(N)))/N
   assert abs(raw-dft)<3e-14;direct+=1
  modes+=1
# Exact rational cardinal-spline Fourier multipliers of normalized sinc^(2k):
# the underlying sum of 2k iid Uniform[-1,1] has width 4k. Implement the
# density of a rescaled Irwin-Hall sum; normalization cancels the denominator.
def spline(x,k):
 if x<=0 or x>=2*k:return 0
 return sum((-1)**i*comb(2*k,i)*(x-i)**(2*k-1) for i in range(min(2*k,floor(x))+1))
def mult(delta,B,k):
 return spline(k*(1+F(delta,B)),k)/spline(F(k),k)
kills=coeff=0
for R in (2,4,8):
 for a in (F(1),F(3,2),F(3)):
  B=R+1;n=ceil(3*B/a);omega=-n*a
  for k in (2,3,5):
   for j in range(-6*R,6*R+1):
    assert mult(F(j,6)-omega,B,k)==0;kills+=1
   assert mult(-n*a-omega,B,k)==1
   # On the shifted line, one-period averaging after filtering isolates only
   # the selected target coefficient, although multiple harmonics pass.
   v=.9;y=.17;theta=.37
   N=8*n+1
   coeffs={}
   for r in range(-2*n,2*n+1):
    m=mult(r*a-omega,B,k)
    if not m:continue
    c=sum(cos(t)*ce(1j*v*cos(t)-1j*r*t) for t in (2*pi*j/N for j in range(N)))/N
    coeffs[r]=c*float(m)*ce(1j*r*theta-r*float(a)*y)
   coeff0=sum(sum(c*ce(2j*pi*j*r/N) for r,c in coeffs.items())*ce(2j*pi*j*n/N) for j in range(N))/N
   assert abs(coeff0-coeffs[-n])<1e-12;coeff+=1
# Check global envelope, ratio L/H, and explicit sinc-power tail normalization.
width=poisson=0
for R in (4,20,120,800,4000):
 for a in (.5,1,2,4):
  H=log(exp(1)+R)/(2*a);B=R+1;K=3.;k=ceil(K*B*log(exp(1)+R));L=4*k/B
  assert (L+pi/a)/H <= 8*K*a+8*a/(B*log(exp(1)+R))+2*pi/log(exp(1)+R)+1e-10
  assert (2-2*k)*log(2)-log(2*k-1)-2*k*log(.9)<=2-.9*k
  width+=1
# Direct quadrature of midpoint-strip harmonic measure and a lower bound on
# an interior set's mass. Normalize t by H, keep test aspect ratios moderate.
for s in (0,.5,1,2,4):
 h=.005
 def kernel(t):return .5/cosh(pi*(t-s))
 total=h*sum(kernel(j*h) for j in range(-4000,4001))
 assert abs(total-.5)<1e-10
 for q in (.15,.4,.7):
  mass=h*sum(kernel(-1+h*(j+.5)) for j in range(round(2*q/h)))
  assert mass>=2*q/(2*cosh(pi*(1+s)))-1e-10;poisson+=1
print("Series-tail ratios, direct circle DFT checks:",modes,direct)
print("Exact exterior-band annihilations, period projections:",kills,coeff)
print("Window/strip/tail estimates and midpoint harmonic masses:",width,poisson)
# Direct physical-line transform for a high sinc power. Composite trapezoidal
# quadrature also checks the modulation sign against a shifted compact band.
quad=0
def sincval(x):return sin(x)/x if x else 1.
for k in (4,6,9):
 h=.01;L=30
 xs=[h*j for j in range(-round(L/h),round(L/h)+1)]
 weights=[sincval(x)**(2*k) for x in xs]; den=sum(weights)
 for q in (-1.3,-1,-.63,-.1,0,.1,.36,.76,1,1.4):
  actual=sum(w*cos(2*k*q*x) for w,x in zip(weights,xs))/den
  pred=float(mult(F(str(q)),1,k))
  assert abs(actual-pred)<2e-10;quad+=1
# Off-center good intervals: analytic primitive of midpoint-strip kernel
# is atan(exp(pi*x))/pi. Compare direct quadrature.
from math import atan
placed=0
for left in (-4,-1.25,-.41,.22,1.1):
 for width0 in (.1,.5,1.5):
  for center in (-2.,0.,3.):
   k0=lambda z:.5/cosh(pi*(z-center))
   M=1000; dx=width0/M
   actual=sum(k0(left+dx*(j+.5)) for j in range(M))*dx
   primitive=lambda x:atan(exp(pi*(x-center)))/pi
   assert abs(actual-primitive(left+width0)+primitive(left))<3e-7
   placed+=1
fill=0
for a in (.45,.73,1.2,2.):
 for R in (4.,9.,16.,24.):
  N=floor((R-1)/a); L=90;delta=2**.5/(L+1)**2
  pts=[(n*a+m*delta,.16*.05**abs(n)*.2**abs(m)) for n in range(-N,N+1) for m in range(-L,L+1)]
  assert max(abs(x) for x,w in pts)<=R
  mass=sum(w for x,w in pts);moment=sum(w*(cosh(x/2)-1) for x,w in pts)
  J=.2-moment;M=1-mass
  assert M>.3 and J>0
  lo,hi=0.,R
  excess=lambda r:2*sinh(r/2)/r-1 if r else 0.
  assert M*excess(hi)>J
  for it in range(55):
   mid=(lo+hi)/2
   if M*excess(mid)>J: hi=mid
   else: lo=mid
  assert abs(M*excess((lo+hi)/2)+moment-.2)<2e-12 and abs(M+mass-1)<1e-14
  fill+=1
print("Independent real-line multipliers, interval harmonic masses, exact-budget fills:",quad,placed,fill)
