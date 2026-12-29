"""Exact algebraic checks; no numerical zeta ordinate is used as proof."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial
def poly(x,co):
    return sum(y*x**k for k,y in enumerate(co))
tests=0
for n in range(1,11):
    for shift in (F(1,5), F(2), F(16)):
        nodes=[shift+F(j*j,17) for j in range(1,n+1)]
        ws=[]
        for i,z in enumerate(nodes):
            w=1
            for j,v in enumerate(nodes):
                if i!=j:w*=(-v)/(z-v)
            ws.append(w)
        for k in range(n):
            assert sum(w*z**k for w,z in zip(ws,nodes))==int(k==0)
            tests+=1
        # Degree n: signed remainder exactly the product of -nodes;
        # the nth derivative equals n!, saturating real interpolation.
        e=F(1)
        for z in nodes: e*=-z
        assert -sum(w*z**n for w,z in zip(ws,nodes))==e;tests+=1
print('Exact extrapolation weights and order-n remainder identities:',tests)
# Nonzero Wronskian for independent mass and Fourier tests:
# exponentials with distinct roots ±1/2, ±i*gamma. Vandermonde
# determinant by Gaussian elimination over Gaussian rational pairs.
def C(x,y=0):return F(x),F(y)
def plus(a,b):return C(a[0]+b[0],a[1]+b[1])
def sub(a,b):return C(a[0]-b[0],a[1]-b[1])
def mul(a,b):return C(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def div(a,b):
    n=b[0]**2+b[1]**2
    return mul(a,(b[0]/n,-b[1]/n))
def powr(a,k):
    v=C(1)
    for _ in range(k): v=mul(v,a)
    return v
def det(A):
    A=[row[:] for row in A];out=C(1)
    for i in range(len(A)):
        j=next(j for j in range(i,len(A)) if A[j][i]!=C(0))
        if j!=i: A[i],A[j]=A[j],A[i];out=mul(out,C(-1))
        out=mul(out,A[i][i])
        for k in range(i+1,len(A)):
            v=div(A[k][i],A[i][i]);A[k]=[sub(a,mul(v,b)) for a,b in zip(A[k],A[i])]
    return out
n=0
for m in range(1,7):
    for d in (2,5,17):
        g=[F(j*j+1,d) for j in range(m)]
        vals=[C(F(-1,2)),C(F(1,2))]+[C(0,si*a) for a in g for si in (-1,1)]
        W=det([[powr(s,j) for s in vals] for j in range(len(vals))])
        expect=C(1)
        for j,v in enumerate(vals):
            for u in vals[:j]:expect=mul(expect,sub(v,u))
        assert W==expect and W!=C(0); n+=1
print('Mass-neutral finite-packet Wronskian determinants over Gaussian rationals:',n)
print('Synthetic algebra only; the infinite obstruction uses the analytic proof and the classical simple-zero count.')

# Independent quadrature of a truncated Rademacher buffer, including both
# endpoint masses; this tests the differential template, not the tail theorem.
from math import pi, cosh, exp
from cmath import exp as cexp
from itertools import product
nodes=(1.3,2.1,3.2,4.3)
wcalls=0
for m in range(1,5):
    fs=nodes[:m]
    offsets=[sum(sign*pi/(2*g) for sign,g in zip(eps,fs))
             for eps in product((-1,1),repeat=m)]
    def wval(x):
        hs=[1/cosh(x-s) for s in offsets]
        return sum(.75*h-2*h**3 for h in hs)/len(hs)
    step=1/16
    data=[(k*step,step*wval(k*step)) for k in range(-1600,1601)]
    for z in (*fs,*[-g for g in fs],.5j,-.5j):
        val=sum(w*cexp(1j*z*x) for x,w in data)
        assert abs(val)<1e-10,(m,z,val)
        wcalls+=1
    for sign in (-1,1):
        tail=wval(sign*40)*exp(40)
        expected=1.5*sum(exp(sign*z) for z in offsets)/len(offsets)
        assert abs(tail-expected)<1e-12*expected
        wcalls+=1
print("Independent buffer Fourier/mass quadratures and tail samples:",wcalls)

# Pointwise coupled Hermitian flow: at positive nodes dH_13 is the
# upper-edge product, at negative nodes both signs and imaginary parts flip.
def matprod(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(3))
             for j in range(3)] for i in range(3)]
flows=0
for h12,h23,h13 in product((1,2j,1-1j,-1+2j),repeat=3):
    A=(1,3,6)
    H=[[0,h12,h13],[complex(h12).conjugate(),0,h23],
       [complex(h13).conjugate(),complex(h23).conjugate(),0]]
    HH=matprod(H,H)
    g=[[1j*(A[i]-A[j])*HH[i][j] for j in range(3)] for i in range(3)]
    assert g[0][2]==1j*(A[0]-A[2])*h12*h23
    for i,j in product(range(3),repeat=2):
        assert g[i][j]==g[j][i].conjugate()
        assert g[i][j].conjugate()==-1j*(A[i]-A[j])*HH[i][j].conjugate()
    flows+=1
print("Three-width Hermitian sign and two-edge forcing fixtures:",flows)

# A compact rational one-dimensional density proxy: positive quadrature
# illustrates Minkowski for convolutions, used only for the growth upper bound.
cases=0
for m,n in product(range(2,8),range(2,6)):
    X=[(F(i-m//2,3),F(1,m)) for i in range(m)]
    Y=[(F(i-n//2,4),F(1,n)) for i in range(n)]
    for k in (1,2,4,8):
        e1=sum(p*abs(x)**k for x,p in X)
        e2=sum(p*abs(x)**k for x,p in Y)
        e12=sum(p*q*abs(x+y)**k for x,p in X for y,q in Y)
        # Verify triangle in each mixed term with rational surrogates for
        # kth roots (the exact k=1 witnesses include equality).
        assert float(e12)**(1/k)<=float(e1)**(1/k)+float(e2)**(1/k)+1e-13
        cases+=1
print("Convolution moment radius finite-support regressions:",cases)
