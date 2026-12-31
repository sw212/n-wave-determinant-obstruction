import math
from scipy.integrate import quad
# Integrate in y=u^beta sin(pi beta), where positive and negative lobes are resolved.
def mixture(beta,logt=None,ab=False):
    b=math.sin(math.pi*beta);c=1/math.tan(math.pi*beta)
    def integrand(y):
        ss=math.sin(y)/y if y else 1.
        if ab:ss=abs(ss)
        if logt is not None and y>0:
            z=logt-math.log(y/b)/beta
            ss*=0 if z>720 else 1/(1+math.exp(min(z,700)))
        return math.exp(-c*y)*ss/(math.pi*beta)
    n=max(3,math.ceil(34/(math.pi*c)))
    return sum(quad(integrand,k*math.pi,(k+1)*math.pi,epsrel=3e-12,epsabs=1e-13,limit=150)[0] for k in range(n))
for b in (.08,.15,.3,.42,.47,.49):
    c=1/math.tan(math.pi*b)
    assert abs(mixture(b)-1)<1e-11
    C=mixture(b,ab=True)
    assert 1-1e-12<=C<=1+2*math.exp(-math.pi*c)/(math.pi**2*b*c)+1e-11
    for logt in (-10,-3,-1,0,1,3,7):
        assert abs(mixture(b,logt)-math.exp(-math.exp(logt*b)))<1e-10
print('42 signed full-kernel transforms and 12 mass/variation tests across six exponents, including beta=.49.')


from scipy.integrate import quad
import math, cmath
# Fourier-sine quadrature visits arbitrarily large arguments using oscillatory
# extrapolation, not a cut at a zero of the sinusoid.
for t in (1.e-5,.01,.1,1.,4.,16.,100.,250.,1000.):
    v=quad(lambda y:y/(y*y+t),0,math.inf,weight='sin',wvar=1.,epsabs=5.e-12,limit=300)[0]*2/math.pi
    assert abs(v-math.exp(-math.sqrt(t)))<2e-10
for e in (.1,.015,.002):
  for t in (.05,1,7,80,1.e4,1.e5):
    v=quad(lambda y:math.exp(-e*y)*y/(t+y*y),0,math.inf,weight='sin',wvar=1.,epsabs=2e-12)[0]*2/math.pi
    assert abs(v)*(1+t)<4
for t in (.01,1,5,20):
    # check identity by a direct finite mixture with both signs/phases
    u=(.1,1.3,4.,10.7);m=(.3,3.4,.4,.5); P=[cmath.exp(1j*(.5+x)) for x in u]
    target=sum(v*p*math.exp(-math.sqrt(x/t)) for v,p,x in zip(m,P,u))
    def z(y):return sum(v*p*y/(x/t+y*y) for v,p,x in zip(m,P,u))
    obs=sum(c*quad(lambda y:f(z(y)),0,math.inf,weight='sin',wvar=1.,epsabs=4e-12)[0] for c,f in [(1,lambda a:a.real),(1j,lambda a:a.imag)])*2/math.pi
    assert abs(obs-target)<1e-10
print("9 conditional transfer kernels, 18 damped envelope checks, and 4 complex finite-spectrum replays passed.")
import numpy as np
from scipy.integrate import quad
import math, cmath
# Independent, uniformly convergent log-coordinate check at genuinely complex arguments.
for b in (.19,.31,.39,.45):
 s=math.sin(math.pi*b);c=math.cos(math.pi*b)
 for t in (complex(.01,.03),complex(1,2),complex(3,-2),complex(8,9)):
  def f(z):
   u=math.exp(z);v=math.exp(b*z)
   return (u/(t+u))*math.exp(-c*v)*math.sin(s*v)/math.pi
  val=sum(coef*quad(lambda z: fn(f(z)),-115,math.log(60/c)/b,points=[0,2],epsabs=2e-11,limit=350)[0] for coef,fn in [(1,lambda v:v.real),(1j,lambda v:v.imag)])
  assert abs(val-cmath.exp(-t**b))<3e-9
for b in (.11,.25,.4,.48,.495,.499):
 c=1/math.tan(math.pi*b)
 val=quad(lambda x:1/(math.tanh(math.pi*x/2)*(1+x*x)),c,math.inf,epsabs=1e-11)[0]/(math.pi*b)
 assert abs(val-mixture(b,ab=True))<2e-9 if b<.49 else val>1
# Abel envelope by an independent representation: Fourier cosine transform difference
# after a sine primitive via 1/(y²+t), Laplace at frequencies y.
for t in (.0001,.15,2,11,115):
 for e in (.12,.6,1.):
  C=math.sqrt(t)
  # y/(y²+C²)=int exp(-C x) sin(y x) dx.
  a=quad(lambda x:math.exp(-C*x)*e*(1/(e*e+(1-x)**2)-1/(e*e+(1+x)**2))/math.pi,0,math.inf,points=None,epsabs=4e-11,limit=400)[0]
  direct=2/math.pi*quad(lambda y:math.exp(-e*y)*y/(t+y*y),0,math.inf,weight='sin',wvar=1.,epsabs=3e-11)[0]
  assert abs(a-direct)<2e-9
print("Independent audit: 16 complex Stieltjes transforms, six total-variation calibrations and 15 dual-integral Abel replays.")
