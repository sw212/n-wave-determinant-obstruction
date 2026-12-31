"""Finite stress algebra with arbitrary atoms including A and repeated sites.
The explicit residual defect is retained; these are NOT sampled optimizers."""
from math import sin,cos
import random
R=random.Random(8331101)
def k(u): return 1. if u==0 else sin(u)/u
def kp(u): return 0. if u==0 else (cos(u)-k(u))/u
def h(u): return 0. if u==0 else 2*sin(u/2)**2/u
def hp(u): return .5 if u==0 else (sin(u)-h(u))/u
for n in range(1,5001):
 A=R.randint(-20,20)/3
 s=[A]+[A+R.randint(0,160)/5 for i in range(R.randint(0,8))]
 m=[R.random()*2 for u in s]; a=10**R.uniform(-2,3); w=[a/(a+u-A) for u in s]
 B=sum(x*y*complex(cos(u),sin(u)) for x,y,u in zip(m,w,s))
 gram=sum(m[i]*m[j]*w[i]*w[j]*k(s[i]-s[j]) for i in range(len(s)) for j in range(len(s)))
 defect=sum(m[i]*(1-w[i])*(hp(s[i])-sum(v*kp(s[i]-u) for v,u in zip(m,s))) for i in range(len(s)))
 rhs=1+gram-2*sum(x*y*(h(u)+A*hp(u)) for x,y,u in zip(m,w,s))-2*a*defect
 assert abs(abs(B-1j)**2-rhs)<1.e-9
print('5,000 arbitrary finite atom configurations: full endpoint identity with exact stationarity defect retained (including boundary, zero frequencies, repeats).')
# The single occupied tone solving h'=0, mass h: pointwise stationarity regardless
# of the ambient cone; no global optimality of that single tone asserted.
import scipy.optimize as so
z=so.brentq(hp,2.,2.8)
for A in [-20,0,1,z]:
 for j in range(-20,31):
  a=2.**j; w=a/(a+z-A); v=h(z)*w; B=v*complex(cos(z),sin(z))
  assert abs(abs(B-1j)**2-(1+v*v-2*v*(h(z)+A*hp(z))))<1e-11
print('204 one-tone stationary calibrations; contact at the endpoint included.')

# Audit against direct time quadrature. Neither sinc nor its analytic derivative
# is used in forming the defect, target norm, and subtracted boundary pairing.
import numpy as np
from numpy.polynomial.legendre import leggauss
nodes, wg = leggauss(64)
x, wt = (nodes+1)/2, wg/2
rng = np.random.default_rng(391013)
def ip(u,v):return np.real(np.sum(wt*u*np.conj(v)))
for _ in range(324):
    A = float(rng.uniform(-4,7)); a=10**rng.uniform(-2.5,2.5)
    s=A+np.r_[0.,rng.uniform(0,35,size=4)]
    if _%3==0:s[2]=A
    m=rng.uniform(.05,1.7,size=len(s)); es=np.exp(1j*s[:,None]*x)
    omega=a/(a+s-A); g=m@es; G=(m*omega)@es
    B=np.dot(m*omega,np.exp(1j*s))
    defect=sum(mj*(1-wj)*ip(1j-g,1j*x*ej) for mj,wj,ej in zip(m,omega,es))
    rhs=ip(1j-G,1j-G)-2*A*ip(1j,1j*x*G)-2*a*defect
    assert abs(abs(B-1j)**2-rhs) < 2e-10,(A,a,rhs)
print("324 independent direct time-domain quadratures verify the signed finite-substitution defect without evaluating sinc derivatives.")
