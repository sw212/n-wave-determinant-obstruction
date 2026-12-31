# Deterministic checks of proof identities; synthetic masses only.
import math,numpy as np
from scipy.special import expit, roots_legendre
sig=expit
x=np.r_[0.,np.geomspace(.001,2e5,150)];m=1+np.sin(x)**2
n=0
for l in np.linspace(-5,15,81):
 a=math.exp(l);k=a/(a+x);W=m@k;q=1-(m@(k*k))/W
 def lf(l):
  h=math.exp(l);return math.log(m@(h/(h+x)))
 e=1e-4
 assert abs(q-(lf(l+e)-lf(l-e))/(2*e))<4e-10
 delta=1-q;R=2/delta
 assert m[x<=R*a].sum()>=delta*W/2;n+=1
print(n,'positive resolvent logarithmic derivatives and local mass witnesses verified.')
# W and M on lacunary blocks, quadrature in x/X, stable logistic for k.
z,w=roots_legendre(42);t=1.5+.5*z;wt=.5*w/np.sqrt(t)
n=0
for T in (400.,625.,900.):
 for f in (.61,.73,.87):
  l=f*T;ts=(math.sqrt(T),T)
  # Background W=a log(a)/(a-1); finite earlier blocks for this replay.
  W=l/(1-math.exp(-l))
  for s in ts:W+=math.exp(s/2)*np.dot(wt,sig(l-s-np.log(t)))
  for beta in (.55,1.,2.,5.):
   # Conservative upper bound M for background and first block;
   # integral_1^infty exp(-y^beta)dy/y <= exp(-1)/beta.
   Ms=math.log(1+math.exp(-l))+l+math.exp(-1)/beta+2*(math.sqrt(2)-1)*math.exp(ts[0]/2)
   assert beta*(T-l)>math.log(2*T)
   Ms+=2*math.exp(-T)
   assert math.log(W)>math.log(Ms)+8;n+=1
print(n,'lacunary positive-measure comparisons with four stretched filters; no phase or optimizer simulation.')
# Fresh independent audit using rational Stieltjes sums, no finite difference.
from fractions import Fraction as Q
total=0
for shape in range(1,10):
 support=[Q(i**2+shape,shape) for i in range(18)]
 mass=[Q(1+(shape*i**3)%11,1+i%4) for i in range(18)]
 for a in [Q(j*j,7) for j in range(1,24)]:
  w=sum(m*a/(a+x) for x,m in zip(support,mass))
  dw=sum(m*x/(a+x)**2 for x,m in zip(support,mass))
  sq=sum(m*(a/(a+x))**2 for x,m in zip(support,mass))
  d=sq/w
  assert dw*a+sq==w and 0<d<1
  assert sum(m for x,m in zip(support,mass) if x<=2*a/d)>=d*w/2
  total+=1
print(total,'fresh exact rational Stieltjes derivative, square-mass and localization checks.')
