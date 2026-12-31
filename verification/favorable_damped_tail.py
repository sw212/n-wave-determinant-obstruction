import cmath, math
from scipy.integrate import quad
atoms=[(0,1+1j),(.3,-2+1j),(1.7,3-4j),(19,-6+2j)]
ci=lambda f,a,b:quad(lambda x:f(x).real,a,b,epsabs=4e-12,limit=500)[0]+1j*quad(lambda x:f(x).imag,a,b,epsabs=4e-12,limit=500)[0]
G=lambda z:sum(m*z/(z+x) for x,m in atoms)
for d in [.15,.27,.39,.46]:
 Q=lambda z:cmath.exp(-z**d)
 H=lambda z:sum(m*Q(x)*z/(z+x) for x,m in atoms)
 def rho(v):return math.exp(-(v**d)*math.cos(math.pi*d))*math.sin((v**d)*math.sin(math.pi*d))/math.pi
 for u in [.01,.99,1.01,15]:
  def K(y):
   v=math.exp(y)
   if abs(math.log(v/u))<1e-6:return sum(m*(u/(u+x))*(v/(v+x)) for x,m in atoms)
   return (u*G(v)-v*G(u))/(u-v)
  h=math.log(u)
  val=ci(lambda y:rho(math.exp(y))*K(y),-300,h)+ci(lambda y:rho(math.exp(y))*K(y),h,80)
  assert abs(val-H(u))<1e-8,(d,u,val,H(u))
 for b in [.51,.9,2.4]:
  angle=.79*math.pi/(2*b)
  def U(z):return cmath.exp(-z**b+z**d)-3/(3+z)
  def ff(x):
   z=cmath.exp(x+1j*angle);c=z.conjugate()
   return (U(c)*H(-c)-U(z)*H(-z))/(2j*math.pi)
  actual=ci(ff,-260,40)+H(3)
  target=sum(m*cmath.exp(-x**b) for x,m in atoms)
  assert abs(actual-target)<3e-8,(d,b,actual,target)
print('16 damped two-resolvent mixtures, including separated scales and a complex endpoint atom; 12 signed sector recoveries checked against exact atomic sums.')

# Independent check of the critical representation, including the endpoint
# atom. Subtract the constant large-v limit before quadrature.
import math, cmath
from scipy.integrate import quad
atoms=[(0.,3-2j),(.31,-1-2j),(3.8,1+3j),(42.,-2+1j)]
G=lambda z:sum(m*z/(z+x) for x,m in atoms)
for c in [.3,1.,3.2,8.]:
 for u in [.011,.8,4.1,133.]:
  K=lambda y:sum(m*u/(u+x)*(1 if x==0 else y*y/(y*y+x)) for x,m in atoms)
  # The subtracted sine integral is 1; use QAWF for the remaining tail,
  # whose integrand decays at least cubically.
  def f(y):return (K(y)-G(u))/y
  def I(part):
   v=quad(lambda y:part(f(y))*math.sin(c*y),0,1,epsabs=5e-12)[0]
   v+=quad(lambda y:part(f(y)),1,math.inf,weight='sin',wvar=c,epsabs=1e-11,limlst=200)[0]
   return v
  h=G(u)+2/math.pi*(I(lambda z:z.real)+1j*I(lambda z:z.imag))
  exact=sum(m*math.exp(-c*math.sqrt(x))*u/(u+x) for x,m in atoms)
  assert abs(h-exact)<1e-9,(c,u,h,exact)
print('16 conditionally mixed critical two-pole sums, complex weights and an endpoint atom; QAWF independently integrates the constant-subtracted oscillatory tail.')

# Independent verification: endpoint contour with unequal critical damping and
# isolated endpoint atom, separate Abel cutoff, analytic coincident divided differences.
import math, cmath
from scipy.integrate import quad
from fractions import Fraction as Fr
def qc(f,a,b): return quad(lambda y:f(y).real,a,b,epsabs=2e-11,limit=350)[0]+1j*quad(lambda y:f(y).imag,a,b,epsabs=2e-11,limit=350)[0]
a0=[(0,1+3j),(.08,-2+2j),(1.1,.3-2j),(9,2+.4j),(23,-1+2j)]
for c in [.3,.85,2.2]:
 for b in [.6,1.1,2.35]:
  ang=min(.41,.91*math.pi/(2*b))
  def rr(z):return sum(m*math.exp(-c*math.sqrt(x))*z/(z+x) for x,m in a0)
  def ker(z):return cmath.exp(-z**b+c*cmath.sqrt(z))-3/(3+z)
  def rays(v):
   z=cmath.exp(v+1j*ang);q=z.conjugate()
   return (ker(q)*rr(-q)-ker(z)*rr(-z))/(2j*math.pi)
  val=qc(rays,-97,25)+rr(3)
  assert abs(val-sum(m*math.exp(-x**b) for x,m in a0))<6e-9
for t in [.1,2.,19.,200.]:
 for eta in [.0001,.02,.3]:
  c=.7
  def amp(y):return math.exp(-eta*y)*y/(y*y+t)
  amp0=quad(amp,0,math.inf,weight='sin',wvar=c,epsabs=4e-12,limlst=200)[0]*2/math.pi
  if eta==.0001:assert abs(amp0-math.exp(-c*math.sqrt(t)))<.00016
  assert (1+t)*abs(amp0)<3.
for x in [Fr(0),Fr(1,8),Fr(17,3)]:
 for u in [Fr(1,13),Fr(5,2),Fr(147)]:
  g=u/(u+x); dg=x/(u+x)**2
  assert g-u*dg==g*g
print('Fresh audit: 9 critical rotated-contour reconstructions, 12 Abel-damped atom checks, and 9 exact collision limits.')
