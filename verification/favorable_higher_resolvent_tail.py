from fractions import Fraction as F
from math import prod,pi
import cmath
from scipy.integrate import quad
for k in range(1,8):
 vs=[1+F(j,k+2) for j in range(1,k+1)]
 for u in [F(1,10),F(1),vs[0]+F(1,10**5),F(3),F(41)]:
  ws=vs+[u]
  cs=[prod(v/(v-u0) for v in ws if v!=u0) for u0 in ws]
  D=prod((u-v)/(u+v) for v in vs)
  assert all(abs(c*D)<=3**(k*k) for c in cs)
  for t in [F(0),F(1),F(7,3),F(13)]:
   assert sum(c*v/(v+t) for c,v in zip(cs,ws))==prod(v/(v+t) for v in ws)
# Cauchy contour with two different complex phase weights; rays after
# spectral integration need not be complex conjugates.
atoms=[(0,2+1j),(.43,2-3j),(1.9,-4+1j),(8,7-5j)]
for beta in [.65,1.,1.8]:
 for k in [1,2,3]:
  vs=[1+j/(k+2) for j in range(1,k+1)];v0=3
  Q=lambda t:prod(v/(v+t) for v in vs)
  H=lambda z:sum(f*Q(t)*z/(z+t) for t,f in atoms)
  alpha=pi*(1-1/(2*beta))+.17;angle=pi-alpha
  def U(z):return cmath.exp(-z**beta)/Q(z)-v0/(v0+z)
  def integrand(x):
   u=cmath.exp(x);zp=u*cmath.exp(1j*angle);zm=zp.conjugate()
   return (U(zm)*H(-zm)-U(zp)*H(-zp))/(2j*pi)
  w=H(v0)+quad(lambda x:integrand(x).real,-45,45,epsabs=1e-10,limit=500)[0]+1j*quad(lambda x:integrand(x).imag,-45,45,epsabs=1e-10,limit=500)[0]
  assert abs(w-sum(f*cmath.exp(-t**beta) for t,f in atoms))<1e-8,(beta,k,w)
print('140 exact full-product identities; 9 integrated weighted contour reconstructions with a boundary atom and non-conjugate rays.')

# Independent mask audit: no difference quotient at moving node is needed.
from fractions import Fraction as Fr
from math import prod
for n in range(1,11):
    v=[Fr(1)+Fr(j+1,n+1) for j in range(n)]
    for x in [Fr(0),Fr(1,7),Fr(3),Fr(100)]:
        for z in [Fr(0),*v,*(u+Fr(1,10**18) for u in v),Fr(200)]:
            if x+z==0:continue
            den=prod(z+u for u in v)
            lhs=(z/(z+x))*prod(u*(z-u)/(u+x) for u in v)
            # work with the cleared polynomial; exact at every collision
            rhs=(-1)**n*prod(v)*z/(z+x)
            for i,u in enumerate(v):
                rhs+=z*prod(z-w for w in v if w!=u)*prod(w/(w-u) for w in v if w!=u)*u/(u+x)
            assert lhs==rhs,(n,z,x)
print("Independent exact mask audit passed at 10 orders, every collision, zero and large spectral arguments, and 10^-18 node perturbations.")
