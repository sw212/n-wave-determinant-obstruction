from math import exp,log,pi,tan,ceil,sqrt
from fractions import Fraction as F
import numpy as np
from scipy.integrate import quad
# Numeric checks for the total-variation bound, including the near-zero endpoint.
for b in (.001,.012,.053,.119,.175,.25):
 c=1/tan(pi*b)
 # v=y*c removes the narrow peak for b near zero.
 val=quad(lambda v:exp(-v)*abs(np.sinc(v/(pi*c))),0,40,epsabs=1e-11)[0]/(pi*b*c)
 assert val<=(1+1e-12)*tan(pi*b)/(pi*b)
# Deterministic envelope tests: uniform compactified filters and a boundary atom.
t=np.r_[np.linspace(0,2,203),np.arange(3,51)]
weights=1+np.cos(t)**2;t[101]=1
for d in (.05,.15,.4):
 inner=t<=exp(-d/2);outer=t>=exp(d/2);band=~(inner|outer)
 f=np.clip((exp(d/2)-t)/(exp(d/2)-exp(-d/2)),0,1)
 for b in (2,8,32,128,1024,np.inf):
  if np.isinf(b):v=(t<=1).astype(float)
  else:
   with np.errstate(over='ignore'):v=np.exp(-np.power(t,b))
  qi=0 if np.isinf(b) else exp(-b*d/2)
  qo=0 if np.isinf(b) or b*d/2>8 else exp(-exp(b*d/2))
  assert np.max(abs(v[inner]-f[inner]))<=qi+1e-12
  assert np.max(abs(v[outer]-f[outer]))<=qo+1e-12
  assert weights@abs(v-f)<=weights[band].sum()+weights[inner].sum()*qi+weights[outer].sum()*qo+1e-9
# For either endpoint convention the thin annulus must absorb an atom at one.
for W in (F(1,7),F(1),F(8),F(193)):
 assert W/(1+W)<=(1+W)-1
print('Six signed-mixture variation checks, 18 compactified thin-band comparisons, and four exact boundary-atom mass checks.')
print('These are transfer-mechanism diagnostics, not observations of the actual optimizer or a proof of all-height cancellation.')

# Fresh audit: independent exact positive-mass enclosure for affine shell
# translation, including an atom on each of its four end points.
from fractions import Fraction as Rat
from itertools import product
count=0
for A,a,scale in product((-7,0,11),(100,200,1000),(Rat(4,3),Rat(3,2),Rat(5,4))):
 H=a+A
 if not (H/scale**2 < A+a/scale <= A+a*scale < H*scale**2):continue
 atoms=[H/scale**2,A+a/scale,H,A+a*scale,H*scale**2]
 for w in product((1,2),repeat=5):
  base=sum(z for t,z in zip(atoms,w) if t<=H)
  lower=sum(z for t,z in zip(atoms,w) if t<=H/scale**2)
  upper=sum(z for t,z in zip(atoms,w) if t<=H*scale**2)
  inner=sum(z for t,z in zip(atoms,w) if A+a/scale<=t<=A+a*scale)
  assert Rat(inner,base)<=Rat(upper,lower)-1
  count+=1
print('%d exact translated-annulus atom tests, including signed, zero, and positive support endpoints.'%count)
