# Algebraic normalizations and finite positive measures, not simulation of actual contacts.
import math
import numpy as np
from scipy.special import logsumexp
ct=0
for b in (.57,.67,1.,2.,7.):
 r=1-1/(2*b); gamma=.08*(1/r-1);K=abs(math.log(gamma/4))/b+1; k=.09
 d=math.log((1+gamma)/(1+math.exp(-b*K))); v=k*math.exp(-K/2)/(1+math.exp(-b*K)); H=max(1.,4*(-math.log(v)+1)); lower=min(d/H,.25)
 for L in (3.,60.,2.e5,3.e9):
  for h in np.linspace(.002,45,47):
   z=h+math.log(L)/b-K
   a=k*L**r*math.exp(z/2)/L
   assert abs(a-k*math.exp((h-K)/2))<1e-12*max(1.,a)
   assert math.log((1+gamma+a)/(1+math.exp(-b*K)))>=lower*h
   ct+=1
# Compute actual smooth filter, U's expansion, and endpoint inequality for atomic data, including endpoint and atoms near the intermediate shifted start.
rng=np.random.default_rng(20261231); nodes=np.r_[0.,np.exp(np.linspace(0.,65.,550))]; logs=1.5+3*rng.random(len(nodes))+np.log1p(nodes)*.17
nc=0
for b in (.62,1.,1.9,4.):
 XX=np.linspace(6.,48.,111);U0=-1e9;X0=-1e9
 for X in XX:
  M=logsumexp(logs-(nodes*np.exp(-X))**b); K=2.; U=X+math.log(M)/b-K
  if nc and X0>0:assert U-U0 >= X-X0-1e-13
  logC=logsumexp(logs[nodes<=math.exp(U)])
  assert logC<=(1+math.exp(-b*K))*M+1e-13
  U0=U;X0=X;nc+=1
print(f'{ct} exact-scale normalization/positive slope evaluations, {nc} atomic filter-shift comparisons with expanding starts.')

import numpy as np
import math
n=0
for tau in (.04,.2,.47,.8):
 for b in np.geomspace(1/3,8,431):
  r=max(0,1-1/(2*b))
  if r+tau>=1:continue
  q=r+tau/3;D=math.pi*(1+r/q)/2; g=math.pi-q*D
  assert 0<D<math.pi and 0<g<math.pi/(2*b) and math.cos(b*g)>0
  if b>=.5:assert abs(math.cos(b*g)-math.sin(math.pi*b*tau/6))<7e-15
  n+=1
k=0
for j in range(8,44):
 lj=2**j; z=math.log(lj)
 for h in np.linspace(z/3,z/.65,43):
  b=z/h;r=1-1/(2*b);l=.5*lj
  assert abs(math.exp(b*h)/lj-1)<1e-14
  assert (1.25*l+.125*l**r*math.exp(h/2))/lj<.78
  k+=1
print(f'{n} admissible uniform contour pairs, {k} moving-power shock-window normalizations in a synthetic positive diagnostic; no actual defects asserted.')


# Independent residue-free check of the two-ray Cauchy reconstruction in §113:
# contour runs outward on the lower ray and inward on the upper ray.
from scipy.integrate import quad
import cmath
cont=0
for tau in (.19,.36):
 for b in (1/3,.48,.5,.69,1.12,1.38):
  r=max(0.,1-1/(2*b));q=r+tau/3
  if r+tau>=1:continue
  g=math.pi*(1-(q+r)/2)
  def U(z):return cmath.exp(-z**b+z**.25)-3/(3+z)
  for t in (.04,.7,1.,8.):
   def f(y):
    z=cmath.exp(y+1j*g)
    return -(U(z)*z/(z-t)).imag/math.pi
   val=quad(f,-50,20,epsabs=1e-8,limit=200)[0]
   assert abs(val-U(complex(t)).real)<2e-8,(tau,b,t,val)
   cont+=1
# Integer Stieltjes masses; [i+1,j] is open on the left, closed on the right.
# For a discrete one-sided interval covering the sharp bound is sum mass / slope.
rng=np.random.default_rng(44378); maximal=0
for size in (13,41,129):
 for j in range(96):
  w=rng.integers(0,9,size)*(rng.random(size)<.18)
  H=np.r_[0,np.cumsum(w)]
  for slope in (.3,1.5,5):
   bad=[i for i in range(size) if any(H[k]-H[i]>=slope*(k-i) for k in range(i+1,size+1))]
   assert len(bad)<=sum(w)/slope+1e-12
   maximal+=1
print(f'Independent audit: {cont} two-ray complex contour reconstructions across the square-root threshold and {maximal} atomic one-sided maximal-cover checks.')
