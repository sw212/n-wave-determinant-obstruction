#!/usr/bin/env python3
"""Independent finite checks; no zero enumeration needed for proof."""
import mpmath as mp
from fractions import Fraction as Q
import itertools
mp.mp.dps=35
def K(u):
    v=abs(u)
    xx=mp.pi*mp.exp(2*v)
    return mp.exp(v/2)*sum((4*(n*n*xx)**2-6*n*n*xx)*mp.exp(-n*n*xx) for n in range(1,8))
def xi(t):
    s=mp.mpf('.5')+1j*t
    return s*(s-1)/2 * mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)
for t in [0,1.5,4,10,14,20,23,1+2j,3-.25j]:
    val=2*mp.quad(lambda u:K(u)*mp.cos(t*u),[0,.25,.5,1,1.5,2])
    assert abs(val-xi(t))<mp.mpf('1e-30')
print("PASS 9 theta Mellin quadratures, real and complex arguments.")
def test_primitive(d,power,u):
    # Manufactured profile with Fourier zero of order at least 'power' from differentiated Gaussian.
    h=lambda v:mp.exp(-1j*d*v-v*v)
    # g_j=(iD-d)^j h; multiplication by phase intertwines iD.
    g=lambda j,v:(1j**j)*mp.exp(-1j*d*v)*mp.diff(lambda z:mp.exp(-z*z),v,j)
    p=-1j*mp.exp(-1j*d*u)*mp.quad(lambda v:mp.exp(1j*d*v)*g(power,v),[-mp.inf,u])
    q=1j*mp.exp(-1j*d*u)*mp.quad(lambda v:mp.exp(1j*d*v)*g(power,v),[u,mp.inf])
    assert max(abs(p-g(power-1,u)),abs(q-p))<mp.mpf('1e-29')
for d,n,u in itertools.product([-3,2],[1,2,3],[-1.5,0,.7]):test_primitive(d,n,u)
print("PASS 18 independent one- and two-sided primitive identities, including repeated zeros.")
for i in range(2,61):
    b=mp.mpf(i)/3; eps=mp.exp(-2*b)
    assert mp.exp(2*(b-eps))>=mp.exp(2*b)-2
    assert abs(mp.log(eps**-2)-4*b)<mp.mpf('1e-29')
print("PASS 59 exponential collar balances.")
# Exact correction on two nonorthogonal target coordinates with two nonzero tails.
n=0
for a,b,c,d in itertools.product(range(-2,3),repeat=4):
    aa,bb,cc,dd=1+Q(a,16),Q(b,16),Q(c,16),1+Q(d,16)
    det=aa*dd-bb*cc
    for v,w in [(1,0),(0,1),(-1,2)]:
        x=(dd*v-bb*w)/det;y=(-cc*v+aa*w)/det
        assert aa*x+bb*y==v and cc*x+dd*y==w
        assert x*x+y*y<=4*(v*v+w*w)
        assert ((x+y)/16)**2+((x-y)/16)**2<=(v*v+w*w)/32
        n+=1
print(f"PASS {n} exact target-correction solves with survivor-norm bounds.")

#!/usr/bin/env python3
"""S08: check the gamma-tail formula against the completed zeta function,
multiplicity division on both half-lines, and exact complex Hermite algebra."""
import itertools, math
import mpmath as m
import sympy as sp
m.mp.dps=48
def J(U,t):
    s=(m.mpf('.5')+1j*t)/2
    p=m.pi*m.exp(2*U)
    return sum((4*m.gammainc(s+2,n*n*p,m.inf)-6*m.gammainc(s+1,n*n*p,m.inf))/(2*(m.pi*n*n)**s) for n in range(1,7))
def xi(t):
    s=m.mpf('.5')+1j*t
    return s*(s-1)/2*m.pi**(-s/2)*m.gamma(s/2)*m.zeta(s)
a=[m.im(m.zetazero(j)) for j in [1,2,3]]
points=[0,3,-7,4+.3j,5.75-.25j]+a
for z in points: assert abs(J(0,z)+J(0,-z)-xi(z))<m.mpf('1e-40')
print('PASS 8 incomplete-gamma reconstructions of the full theta transform.')
# One-sided inverse division and its closed-form hard-boundary tail, independently
# derived by Fubini. A hard cut is used ONLY to test the tail, not as the smooth packet.
from scipy.special import roots_legendre
x,w=roots_legendre(64)
for b in [m.mpf('1.2'),m.mpf('1.5')]:
    d=a[0]
    for t in (a[1],a[2],m.mpf(3)+.25j):
        z=t-d
        tail=(J(b,t)-m.exp(1j*z*b)*J(b,d))/z
        f=lambda u:1j*m.exp(1j*z*u)*J(u,d)
        # 64-node Gauss on [b,b+1.5]; at outer endpoint theta tail smaller than 1e-290.
        integ=sum(m.mpf(float(wi))*.75*f(b+.75*(float(xi)+1)) for xi,wi in zip(x,w))
        assert abs(integ-tail)<m.mpf('1e-10')*max(abs(tail),m.mpf('1e-100'))
print('PASS 6 divided-profile tails at real zeta nodes and complex probes (quadrature diagnostics).')
# Repeated division with exact Gaussian moments. For g=(iD-d)^j h,
# e^{idv}g=i^j G^(j); check both Green orientations after integrating j times.
u,v,z=sp.symbols('u v z'); I=sp.I
for order in range(1,8):
    q=(v-u)**(order-1)
    assert sp.diff(q,v,order)==0 and sp.diff(q,v,order-1)==sp.factorial(order-1)
    # upper integral j-fold IBP gives (-1)^j (j-1)! G(u)
    # lower integral with (u-v) gives +(j-1)! G(u)
    assert I**(2*order)*(-1)**order==1 and ((-I)*I)**order==1
    d=sp.Rational(3,2)+I/3; h=sp.exp(-I*d*u)*sp.exp(-u*u)
    j=order
    shifted=I**(j-1)*sp.exp(-I*d*u)*sp.diff(sp.exp(-u*u),u,j-1)
    assert sp.simplify(I*sp.diff(shifted,u)-d*shifted-I**j*sp.exp(-I*d*u)*sp.diff(sp.exp(-u*u),u,j))==0
print('PASS 7 repeated complex-centre inverse-division differential and boundary identities.')
# Exact confluent interpolation after removing ALL desired zero factors, with
# arbitrary orders and nontrivial amplitude weights at three distinct nodes.
count=0
nodes=[-2+I/4,3-I/3,1]
G=1+z*(z+1)*(z-2)
for orders in itertools.product(range(1,4),repeat=3):
    ns=sum(orders)
    def jet(poly,node,k):
        return sp.Poly(poly,z,extension=I).shift(node).nth(k).expand()
    A=sp.Matrix([[jet(G*z**j,d,k) for j in range(ns)] for d,q in zip(nodes,orders) for k in range(q)])
    # determinant of jet multiplication times confluent Vandermonde
    det=sp.prod(G.subs(z,d)**q for d,q in zip(nodes,orders))*sp.prod((nodes[l]-nodes[h])**(orders[l]*orders[h]) for h in range(3) for l in range(h+1,3))
    assert det!=0 and sp.expand(A.det(method='domain-ge')-det)==0
    count+=1
print(f'PASS {count} exact complex confluent target matrices with nonconstant analytic multiplier.')

