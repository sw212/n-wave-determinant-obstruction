"""Independent quadrature of the original defect and overlap; mpmath >=1.2."""
import mpmath as m
m.mp.dps=50
t=m.pi**2/72; d=6*t; a=d/2; pi=m.pi; q=m.mpf
def measure(points,b,F):
 pts=sorted(set([-q('.5'),q('.5')]+[p for p in points if abs(p)<q('.5')]))
 def quad(f): return sum(m.quad(f,[l,r]) for l,r in zip(pts,pts[1:]))
 def b0(x):return pi/(2*d)*m.cos(pi*x/d) if abs(x)<a else 0
 mass=quad(b);mean=quad(lambda x:x*b(x)); assert abs(mass-1)<q('1e-45') and abs(mean)<q('1e-45')
 A=quad(lambda x:b(x)**2); C=2*quad(lambda x:F(x)*(1-F(x)))
 E=C-t*(3-A); R=quad(lambda x:b(x)*b(x+d)); n2=quad(lambda x:(b(x)-b0(x))**2)
 return E,R,n2
def base(x):return pi/(2*d)*m.cos(pi*x/d) if abs(x)<a else 0
def cdf(x):return 0 if x<=-a else 1 if x>=a else (1+m.sin(pi*x/d))/2
for k in range(1,9):
 e=q('0.001')
 def b(x):return base(x)+(e*m.cos(2*k*pi*(x+a)/d) if abs(x)<a else 0)
 def F(x):return cdf(x)+(e*d/(2*k*pi)*m.sin(2*k*pi*(x+a)/d) if abs(x)<a else 0)
 E,R,n2=measure([-a,a],b,F)
 assert abs(E/n2-t*(1-q(1)/(4*k*k)))<q('1e-40') and R==0
for power in [3,5,7,9]:
 s=q(10)**-power
 for A in [q('0.5'),q(1),q(2)]:
  cells=[(-a-s,-a+s,A),(a-s,a+s,A),(-d/8,d/8,-16*s*A/d)]
  def b(x):return base(x)+sum(v for l,r,v in cells if l<x<r)
  def F(x):return cdf(x)+sum(v*max(0,min(r,x)-l) for l,r,v in cells)
  points=[-a,a]+[p for l,r,v in cells for p in (l,r)]
  E,R,n2=measure(points+[x-d for x in points],b,F)
  assert abs(n2-(4*s+64*s*s/d)*A**2)<q('1e-44')
  assert abs(R-2*s*A*A)<=A*s*s/t and abs(R/E-1/(2*t))<300*s
print("8 independent Fourier modes: direct CDF-distance and mass integrals recover t(1-1/(4k²)).")
print("12 matched endpoint-sliver densities: direct mean, squared distance, deficit and shifted overlap pass.")

