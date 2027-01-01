"""Independent original-functionals vs positive remainders; mpmath >=1.2."""
import mpmath as m
m.mp.dps=35
t=m.pi**2/72;d=6*t;a=d/2;z=m.mpf(0)
def quad(f,x):
 return sum(m.quad(f,[u,v]) for u,v in zip(x,x[1:]))
def arcs(pts,l,r):return sorted({l,r}|{q for q in pts if l<q<r})
for k in range(1,19):
 cut=[z]+[m.mpf(j)/15 for j in [2,3,7,10,14,15]]
 w=[(k*(i+3)**2+5*i+2)%11 for i in range(6)]
 if k%3==0: w[1:4]=[0]*3
 if k%4==0: w[0]=w[-1]=0
 norm=sum((v-u)*h for u,v,h in zip(cut,cut[1:],w))
 w=[h/norm for h in w];mean=sum((v*v-u*u)*h/2 for u,v,h in zip(cut,cut[1:],w))
 cut=[u-mean for u in cut];cells=list(zip(cut,cut[1:],w))
 def b(x):return sum(h for u,v,h in cells if u<x<v)
 def F(x):return sum(h*max(0,min(v,x)-u) for u,v,h in cells)
 def F0(x):return 0 if x<=-a else 1 if x>=a else (1+m.sin(m.pi*x/d))/2
 def b0(x):return m.pi/(2*d)*m.cos(m.pi*x/d) if abs(x)<a else 0
 def G(x):return F(x)-F0(x)
 def g(x):return b(x)-b0(x)
 def P(fn,x):return fn(x)-fn(x+d)-fn(x-d)
 def cubic(s):return max(0,s)**3/6
 spread=sum(h*j*(cubic(r-u-d)-cubic(r-v-d)-cubic(l-u-d)+cubic(l-v-d)) for u,v,h in cells for l,r,j in cells)*2
 A=sum(h*h*(v-u) for u,v,h in cells)
 C=2*quad(lambda x:F(x)*(1-F(x)),cut)
 R=sum(h*j*max(0,min(v,r-d)-max(u,l-d)) for u,v,h in cells for l,r,j in cells)
 E=C-t*(3-A)
 pts=arcs([x+j*d for x in cut+[-a,a] for j in (-1,0,1)],-a,a)
 W=quad(lambda x:t*P(g,x)**2-2*P(G,x)**2,pts)
 assert W>=-m.mpf('1e-31') and spread>=-m.mpf('1e-31')
 assert abs(E-2*t*R-W-2*spread)<m.mpf('1e-30')
print('18 asymmetric/disconnected nonuniform histograms: defect minus twice t overlap = antiperiodic gap + twice expected excess distance, error < 1e-30.')
from fractions import Fraction as f
def atan(z):
 s=sum((-1)**i*z**(2*i+1)/(2*i+1) for i in range(30));return s,s+z**61/61
l,h=atan(f(1,5));u,v=atan(f(1,239));lo=(16*l-4*v)**2/72;hi=(16*h-4*u)**2/72;dl,dh=6*lo,6*hi
el=(dl*(1+(1-dh)/2)-1+lo)/(6*dh-1);eh=(dh*(1+(1-dl)/2)-1+hi)/(6*dl-1)
floorl=2/(1-lo-el);floorh=2/(1-hi-eh)
assert 0<el<eh<1-hi-dh and 1+(1-dh)/2>6*eh and 6*(1-hi)>1+(1-dl)/2
assert f('2.34014136823231')<floorl<floorh<f('2.34014136823233')
print('Exact Machin rational enclosure: 2.34014136823231 < floor < 2.34014136823233; cutoff and denominator conditions pass.')

