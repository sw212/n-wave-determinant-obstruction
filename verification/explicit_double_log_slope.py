#!/usr/bin/env python3
"""Independent diagnostics for S09; does not establish RH or the asymptotic theorem."""
from fractions import Fraction as Q
import itertools, math
import mpmath as mp
import sympy as sp

x,s,c=sp.symbols('x s c',real=True, positive=True)
a=(1-s)*sp.cos(c*s)/2+sp.sin(c*(1-s))/(2*c)
# Product-to-sum identity underlying the autocorrelation; no numerical test.
u=sp.symbols('u',real=True)
primitive=(u*sp.cos(c*s))/2+sp.sin(c*(2*u+s))/(4*c)
assert sp.trigsimp(sp.diff(primitive,u)-sp.cos(c*u)*sp.cos(c*(u+s)))==0
assert sp.trigsimp(primitive.subs(u,sp.Rational(1,2)-s)-primitive.subs(u,-sp.Rational(1,2))-a)==0
assert sp.simplify(sp.limit(a/(1-s),s,1)-(1+sp.cos(c))/2)==0
print("PASS exact cosine autocorrelation and endpoint slope identities.")

mp.mp.dps=50
cc=mp.sqrt(2); k=cc/(2*mp.sin(cc/2))
aa=lambda v:k*k*((1-v)*mp.cos(cc*v)/2+mp.sin(cc*(1-v))/(2*cc))
bb=lambda v:k*mp.cos(cc*v)
A=aa(0); C=2*mp.quad(lambda v:v*aa(v),[0,1]); lam=mp.mpf('.5')+mp.cot(1/mp.sqrt(2))/mp.sqrt(2)
assert abs(2*mp.quad(aa,[0,1])-1)<mp.mpf('1e-46')
assert abs(A+C-lam)<mp.mpf('1e-46')
assert abs(mp.quad(bb,[-.5,.5])-1)<mp.mpf('1e-46')
count=0
for j in range(21):
    v=mp.mpf(j)/20
    ov=mp.quad(lambda u:bb(u)*bb(u+v),[-mp.mpf('.5'),mp.mpf('.5')-v])
    assert abs(ov-aa(v))<mp.mpf('1e-46')
    count+=1
for t in [0,.5,1.25,3,7,10,20,50,100]:
    lhs=2*mp.quad(lambda w:aa(w)*mp.cos(t*w),[0,1])
    rhs=abs(mp.quad(lambda w:bb(w)*mp.exp(1j*t*w),[-.5,0,.5]))**2
    assert lhs>=0 and abs(lhs-rhs)<mp.mpf('1e-44');count+=1
print(f"PASS {count} independent autocorrelation and nonnegative pair-test quadratures.")
print("A =",mp.nstr(A,20)," C =",mp.nstr(C,20))
print("Explicit upper double-log slope =",mp.nstr(4/(3-lam),25))
# Exhaustive multiplicity-label graph examples: closed-neighbourhood
# Caro-Wei expected size and optimal distinct separated selection.
count=0
for m in itertools.product(range(1,4),repeat=5):
    for eps in (0,1,2):
        N=sum(m)
        P=sum(m[i]*m[j] for i in range(5) for j in range(5) if abs(i-j)<=eps)
        expectation=sum((Q(m[i],sum(m[j] for j in range(5) if abs(i-j)<=eps)) for i in range(5)),Q(0))
        best=max(sum(c) for c in itertools.product([0,1],repeat=5)
                 if all(not(c[i] and c[j]) for i in range(5) for j in range(i+1,5) if j-i<=eps))
        assert max(Q(N*N,P),Q(3*N-P,2))<=expectation<=best
        count+=1
print(f"PASS {count} exhaustive labelled-multigraph multiplicity-to-distinct selection bounds.")
# Exact Lagrange coefficient majorization at rational complex probes (use
# squared moduli comparisons, not rounding).
I=sp.I
for n in range(2,7):
    points=[sp.Rational(j*j+j,2) for j in range(n)]
    R=points[-1]+1
    for z in [I*R,-I*R,sp.Rational(1,4)*R+I*sp.Rational(1,2)*R]:
        for j,xj in enumerate(points):
            pol=sp.prod((z-xk)/(xj-xk) for k,xk in enumerate(points) if k!=j)
            norm2=sp.expand_complex(pol*sp.conjugate(pol)).expand()
            bound=(2*R)**(2*(n-1))/(sp.factorial(j)*sp.factorial(n-1-j))**2
            assert norm2<=bound
print("PASS 60 exact rational complex Lagrange majorants on spaced node lists.")

# Exact interval enclosures for A,C from alternating Taylor series at u^2=1/2.
S=lambda n:sum(((-1)**j*Q(1,2)**j/math.factorial(2*j+1) for j in range(n+1)),Q(0))
V=lambda n:sum(((-1)**j*Q(1,2)**j/math.factorial(2*j) for j in range(n+1)),Q(0))
slo,shi=S(3),S(4); vlo,vhi=V(3),V(4)
alo=(1+slo*vlo)/(2*shi**2); ahi=(1+shi*vhi)/(2*slo**2)
llo=Q(1,2)+vlo/shi; lhi=Q(1,2)+vhi/slo
clo,chi=llo-ahi,lhi-alo
assert Q(1)<alo<=ahi<Q(102,100)
assert Q(31,100)<clo<=chi<Q(34,100)
assert (Q(9,2)-Q(9,4)*ahi-chi)/2>(3-llo)/2
assert Q(9)/(9*ahi+4*chi)>(3-llo)/2
print("PASS exact rational interval enclosures and the two-regime integer refinement.")


# Independent audit checks; finite diagnostics, not a proof of RH or of a limit.
# All closed-pair graph data in this test are exact, including abstract graphs
# that do not occur as one-dimensional distance graphs.
from fractions import Fraction as Fr
for n in (1,2,3,4,5):
    edges=list(itertools.combinations(range(n),2))
    for mask in range(1<<len(edges)):
        neigh=[1<<i for i in range(n)]
        for bit,(i,j) in enumerate(edges):
            if (mask>>bit)&1: neigh[i]|=1<<j; neigh[j]|=1<<i
        ks=[m.bit_count() for m in neigh]; pair=sum(ks)
        lower=max(Fr(n*n,pair),Fr(3*n-pair,2))
        expectation=sum((Fr(1,k) for k in ks),Fr(0))
        best=max(I.bit_count() for I in range(1<<n) if all(not((I>>i)&1) or (I&neigh[i]).bit_count()==1 for i in range(n)))
        assert lower<=expectation<=best
print("PASS 1099 complete labelled-graph cases through five vertices (independent enumeration).")
dimer=0
for n in range(1,81):
    for k in range(n//2+1):
        p=(n-2*k)+4*k
        assert Fr(3*n-p,2)==n-k
        dimer+=1
print(f"PASS {dimer} exact singleton/dimer equality witnesses.")

# Autocorrelation perturbations, using an independent exact polynomial basis.
# Generating a primitive with two vanishing endpoints puts mass exactly zero.
X=sp.symbols('X')
qpert=0
for i in range(7):
    for j in range(7):
        G=sp.Poly((1-X**2)*(X**i+2*X**j),X)
        # Work on [-1,1], which rescales the perturbation energy: g=2 G'.
        dG=G.diff()
        def integrate(p):
            return sum((2*v/sp.Rational(k+1) for (k,),v in p.terms() if k%2==0),sp.Integer(0))
        G2=integrate(G*G)/2
        g2=2*integrate(dG*dG)
        assert G2 <= g2/4
        # The true derivative of the absolute-distance potential is 2G in
        # the original interval. Integration by parts gives its signed form.
        U=G.integrate()
        assert integrate(dG*U)/2 == -G2
        qpert+=1
print(f"PASS {qpert} mass-zero polynomial perturbations: exact energy sign and coercivity.")

# Compare the finite prime polynomial's directly integrated square with its
# frequency-side formula for translated intervals, including large and negative
# centres. These computations illustrate the normalization, not zeta asymptotics.
H0=mp.log(65); primes=list(sp.primerange(2,65))
pmap={}
for pp in primes:
    power=int(pp)
    while power<=64:
        k0=mp.log(power); pmap[power]=2/H0*mp.log(int(pp))/mp.sqrt(power)*mp.sqrt(aa(k0/H0))
        power*=int(pp)
freq=[(mp.log(i),u) for i,u in pmap.items()]
P0=lambda t:sum(u*mp.cos(w*t) for w,u in freq)
nprobe=0
for T0 in [mp.mpf('-1e12'),mp.mpf('-2.5'),mp.mpf('0'),mp.mpf('3.25'),mp.mpf('1e12')]:
    for L0 in [mp.mpf('1.125'),mp.mpf('7.25')]:
        def mean_cos(w):
            return mp.cos(w*T0)*mp.sinc(w*L0/2)
        val=sum(p*q*(mean_cos(w-v)+mean_cos(w+v))/2 for w,p in freq for v,q in freq)
        actual=mp.quad(lambda u:P0(T0+u)**2,[-L0/2,0,L0/2])/L0
        assert abs(actual-val)<mp.mpf('1e-36')
        nprobe+=1
print(f"PASS {nprobe} translated finite-prime mean squares against direct quadrature (including ±10^12).")
