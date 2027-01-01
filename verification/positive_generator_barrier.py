from fractions import Fraction as R
# Constant enclosures, plus exact cdf/collision identity on rational polygonal densities.
def atan(x):
 h=sum(((-1)**j*x**(2*j+1)/(2*j+1) for j in range(31)),R())
 return h-x**63/63,h
a,b=atan(R(1,5)); y,z=atan(R(1,239));lo=16*a-4*z;hi=16*b-4*y
t0,t1=lo**2/72,hi**2/72;d0,d1=6*t0,6*t1
assert d1<1 and 2/(1-t0)>R('2.317706150297306') and 2/(1-t1)<R('2.317706150297310')
A=R(3,2);c0=(3-A-d1/4)/(3-d0*A);c1=(3-A-d0/4)/(3-d1*A)
assert 0<c0<c1<d0 and R('2.729175398810764')<2/c1<=2/c0<R('2.729175398810771')
from itertools import product
n=5;cases=0
for weights in product(range(4),repeat=n):
 if not sum(weights):continue
 p=[R(k,sum(weights)) for k in weights]; h=R(1,n); w=R()
 A=sum(x**2 for x in p)/h
 C=sum(x*x*h/3 for x in p)+2*sum(p[i]*p[j]*(j-i)*h for i in range(n) for j in range(i+1,n))
 cf=R()
 for x in p:
  cf+=2*h*(w*(1-w)+x*(1-2*w)/2-x*x/3);w+=x
 assert C==cf and C+t0*A>=3*t0 if A<=3 else C==cf
 cases+=1
print(cases,'exact rational step densities; C via pairwise distance versus integrated CDF, calibrated inequality and both rational constant enclosures PASS.')
