import cmath,math
from scipy.integrate import quad
def contour(t,b,alpha):
 def f(v):
  u=math.exp(v); k=u*cmath.exp(1j*alpha);z=-k
  y=-z**b
  if v < -20:Q=y+y*y/2+z/(1+z)
  else:Q=cmath.exp(y)-1/(1+z)
  return (Q*k/(k+t)).imag/math.pi
 return 1/(1+t)+quad(f,-70,46,epsabs=1e-10,limit=600,points=[-5,0,1,5,9,14,22])[0]
for b in (.5,.515,.55,.61,.7,.85,1):
 nu=math.pi-math.pi/(2*b)
 for delta in (.12,.26):
  for t in (0,.07,.85,3.5,17):
   assert abs(contour(t,b,nu+delta)-math.exp(-t**b))<3e-9
print('70 independent scalar complex-ray kernel replays above and at the square-root index, including the atom at the endpoint.')

# Independent Cauchy inversion on a non-real finite phase measure: no
# conjugation of the integrated complex resolvent is valid here.
import numpy as np
from scipy.integrate import quad_vec
X=np.array([0.,.09,.76,2.,8.5,43.,160.])
mu=np.array([1.,.7,.11,1.25,.9,1.7,.62])*np.exp(1j*(X+.83))
replays=0
for scale in (.08,1.,17.):
 for beta in (.5,.56,.74,1.):
  for extra in (.17,.39):
   alpha=np.pi-np.pi/(2*beta)+extra
   def signed(v):
    u=np.exp(v); k=u*np.exp(1j*alpha); K=[k,np.conj(k)]
    t=X/scale
    return sum(sgn*(np.expm1(-(-h)**beta)-h/(1-h))*np.sum(mu*h/(t+h)) for h,sgn in zip(K,[1,-1]))/(2j*np.pi)
   # For very large positive v use F-1/(1-h) instead of cancelling.
   def density(v):
    if v<0:return signed(v)
    u=np.exp(v); k=u*np.exp(1j*alpha)
    return sum(sgn*(np.exp(-(-h)**beta)-1/(1-h))*np.sum(mu*h/(X/scale+h)) for h,sgn in [(k,1),(k.conjugate(),-1)])/(2j*np.pi)
   got=np.sum(mu*scale/(scale+X))+quad_vec(density,-75,40,epsabs=3e-11,epsrel=3e-11,points=[-3.,0.,2.,7.,13.])[0]
   assert abs(got-np.sum(mu*np.exp(-(X/scale)**beta)))<2e-9
   replays+=1
print(replays,'asymmetric phase-measure replays of the two distinct complex resolvents including endpoint mass.')
