from math import exp,log,sqrt
from scipy.integrate import quad
from scipy.optimize import brentq
for b in [.57,.75,1.,1.7,4.]:
 r=1-1/(2*b);K=.58
 for c in [1.,2.,6.,11.]:
  # Test normalized recovery cost by optimizing at the theoretical saddle.
  v=(c/(2*b*K))**(1/(b-.5))
  g=lambda z:c*sqrt(z)-K*z**b
  assert abs(g(v)/(c**(1/r))-r*(1/(2*b*K))**((1-r)/r))<1e-8*max(1,g(v)/(c**(1/r)))
  assert all(g(v)>=g(v*y) for y in [.05,.5,.95,1.05,1.8,15.])
  I=quad(lambda z: c*.5/sqrt(z)*exp(-c*sqrt(z)/2),1.,float('inf'))[0]
  assert abs(I-2*exp(-c/2))<2e-10
 for delta in [.1*(1/r-1),.8*(1/r-1)]:
  k=.02; T=1/r-1-delta
  u=brentq(lambda u:u-T-k*u**(1-r),T,2+2/r)
  for lm in [2.2,7.,24.]:
   t=(lm*u)**(1/b)
   assert abs((t**b-T*lm-k*lm**r*sqrt(t))/lm)<2e-10
print('20 saddle and damped-layer checks; 30 dimensionless burst-radius calibrations. No actual failure sequence is asserted.')

# Independent replay. Atomic layer cake at and away from the cutoff; no continuum interpolation.
from math import sin,cos,pi
import numpy as np
nlayer=nray=nsine=0
for b in (.59,.72,1.02,2.4):
 r=1-1/(2*b); q=(1+r)/2; D=.5*pi*(1+r/q);gam=pi-q*D; K=cos(b*gam)/2
 assert 0<gam<pi/(2*b)
 for c in (1.,2.,4.5,9.):
  for t in (0.,.03,1.,1.001,3.,21.):
   def tail(y):return np.exp(-y) * float((y/c)**2>=t)
   obs=quad(tail,0.,max(60.,c*sqrt(t)+36),points=[c*sqrt(t)])[0]
   assert abs(obs-exp(-c*sqrt(t)))<4e-13
   nlayer+=1
  for R in np.geomspace(.01,17,30):
   v=(c/(2*b*K))**(1/(b-.5))*R
   saddle=r*(2*b*K)**(-(1-r)/r)*c**(1/r)
   assert c*sqrt(v)*cos(gam/2)-v**b*cos(b*gam) <= saddle-K*v**b+2e-12*max(1,saddle)
   nray+=1
for x in (.03,.8,1,4,50,250):
 for sig in (.01,.15,1.,7.):
  val=quad(lambda y:exp(-sig*y)/y,x,float('inf'),weight='sin',wvar=1.)[0]
  assert abs(val)<3
  nsine+=1
print(f'Independent audit: {nlayer} endpoint/atomic layer integrals, {nray} rotated recovery-ray damping inequalities, {nsine} Abel-sine tails over varying lower endpoints.')
