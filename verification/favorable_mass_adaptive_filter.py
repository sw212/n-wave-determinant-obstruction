import numpy as np, cmath,math
from scipy.integrate import quad
# Independent contour test above index one, where the small-endpoint
# subtraction is O(u), not O(u^beta). Real and imaginary kernels tested.
X=np.array([0,.35,1.8,9.3,21.]);C=np.exp(1j*X)*np.array([.7,1.,.8,.3,1.9])
def raw(a,b,alpha):
 def f(y):
  u=math.exp(y)
  z=u*cmath.exp(1j*alpha)
  def summ(k):
   # z_c=-k sits on a bank in the decaying sector
   n=cmath.exp(-(-k)**b)-1/(1-k) if y>=0 else np.expm1(-(-k)**b)-k/(1-k)
   return n*sum(C*k/(k+X/a))
  return (summ(z)-summ(z.conjugate()))/(2j*math.pi)
 return sum(C*a/(a+X))+sum(k*quad(lambda y:fun(f(y)),-44,22,points=[-3,0,1,3,6,11,17],epsabs=1e-9,limit=500)[0] for k,fun in [(1,np.real),(1j,np.imag)])
for a in (.2,3,41):
 for b in (1.2,2.,3.,5.):
  alpha=math.pi*(1-1/(2*b))+.18/b
  assert abs(raw(a,b,alpha)-sum(C*np.exp(-(X/a)**b)))<5e-8
print('Twelve superlinear-exponent rotated contours against an asymmetric finite phase measure; four exponents, including beta=5.')
# Test the split exponential tail estimate uniformly as h approaches zero.
n=0
for L in (8.,32.,128.,1e4):
 for b in (.5,.56,.8,1.,1.5,4):
  r=1-1/(2*b);h=(math.pi*r+1/L)/(math.pi-1/L)
  # integrate in v=u^beta/L; avoid overflow.
  low=2**b/L
  I=quad(lambda t: math.exp(h*t/b-math.exp(t)),math.log(low),5,epsabs=5e-10)[0]/b
  assert I<4*(1+math.log(L));n+=1
print(n,'scaled exponential-tail checks, including the critical interpolation exponent.')

# Independent audit of the scalar inputs: resolvent envelope (not a
# numerical assumption about the actual favorable measure), including
# the low-h Gaussian growth and the endpoint-dependent angular decay.
cnt=0
for b in (.5,.5001,.58,1.,2.7,7.):
 for L in (16.,211.,2e4):
  r=1-1/(2*b);d=math.pi-1/L;alpha=math.pi*r+1/L;h=alpha/d
  assert 0<h<1 and abs(math.cos(b*(math.pi-alpha))-math.sin(b/L))<3e-15
  for u in (.004,.3,1.,3.1,201.):
   for x in (0.,.002,.9,160.,1e5):
    for theta in (alpha,-alpha,d):
     z=u*cmath.exp(1j*theta)
     assert abs(z/(z+x)) <= (1+1e-12)/math.cos(theta/2)*max(1,u)/(1+x)
     cnt+=1
print(cnt,'complex-resolvent envelope evaluations, including point masses at the endpoint and both contour banks.')
