"""Finite identity and numerical fixtures only. No tests of the limiting compactness theorem."""
from cmath import exp
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial, cos, cosh, sinh, pi
# Exact Taylor tail ratios for n=2k+1, including large v.
tests=0
for v in [Q(1,8),Q(3,5),Q(1),Q(4),Q(9),Q(20)]:
    k=2*int(v*v+1)+1
    B=v*v/(4*(2*k+2))
    assert 0<B<Q(1,8)
    # Upper bound via e^B<=1/(1-B): sum of (1+2j/n)B^j/j! for j>=1.
    assert B/(1-B)+2*B/((2*k+1)*(1-B))<1
    for j in range(1,25):
        actual=(v*v/4)**j * Q(factorial(2*k)*comb(2*k+2*j+1,j),factorial(2*k+2*j))
        simplified=(v*v/4)**j*Q(2*k+2*j+1,2*k+1)*Q(factorial(2*k+1),factorial(j)*factorial(2*k+j+1))
        assert actual==simplified<= (1+Q(2*j,2*k+1))*B**j/factorial(j)
        tests+=1
print("Exact odd-mode Taylor tail coefficients and sign certificates:",tests)
# Direct bounded-mass inversion and negative-mode inequalities on arbitrary retained subsets.
n=12; p=.75; v=.8; M=1; t=.0005
theta=[2*pi*j/n for j in range(n)]
target=[p*cos(x)*exp(1j*v*cos(x)) for x in theta]
weights=[.14,.27,.09,0,0,.23,.03,.15];assert sum(weights)<=M
g=[sum(q*exp(1j*(j-2)*x) for j,q in enumerate(weights)) for x in theta]
cost=[abs(a-b)**2 for a,b in zip(g,target)]
d=-sum(f.real*cos(3*x) for f,x in zip(target,theta))/n
assert d>0
ys=[z.imag**2 for z in target];low=sum(z<=t for z in ys)/n
ct=0
for k in range(1,n+1):
    for S in combinations(range(n),k):
        S=set(S); overlap=S & {(-j)%n for j in S}
        e=sum(cost[j] for j in S)/k; frac=k/n
        assert sum(ys[j] for j in overlap)/n<=frac*e+1e-12
        assert d<=2*frac*e**.5+(M+p)*(1-2*frac+low+frac*e/t)+1e-12
        ct+=1
print("Bounded mass overlap and coefficient inequalities on finite subsets:",ct)
# Complex shift majorant, calculated from finite convolution Taylor expansion.
ct=0
for v in [.1,.5,1.,2.]:
    for tau in [.15,.4,.8]:
        N=50;c={}
        for k in range(N+1):
            for j in range(k+2):
                n=k+1-2*j
                c[n]=c.get(n,0)+ (1j*v)**k/factorial(k)*comb(k+1,j)/(2**(k+1))
        weighted=sum(abs(y)*cosh(n*tau) for n,y in c.items())
        assert weighted+1e-12>=sinh(tau)*exp(v*sinh(tau)).real
        assert sum(map(abs,c.values()))>1
        ct+=1
print("Pure mass and imaginary-shift budget certificates:",ct)
# Independent replay: project complex sums with genuine two-coordinate Haar readouts.
# On this finite torus there is no wraparound in either coordinate for any frequency difference tested.
from cmath import exp as cexp
from math import isclose
q=17; theta=2*pi/q
atoms={(-3,0):.07,(0,0):.1,(2,0):.13,(2,1):.23,(-2,-1):.17,(3,2):.19}
grid=[[sum(m*cexp(1j*theta*(a*h+b*j)) for (a,b),m in atoms.items()) for j in range(q)] for h in range(q)]
ct=0
for n in range(-5,6):
    proj=sum(grid[h][j].real*cexp(-1j*n*theta*h) for h in range(q) for j in range(q))/(q*q)
    assert abs(proj-(atoms.get((n,0),0)+atoms.get((-n,0),0))/2)<1e-13
    ct+=1
print("Independent two-coordinate Haar real-frequency projections:",ct)
# Independent exact small-time sign (Taylor polynomial plus rational geometric remainder) at n=3.
ct=0
for v in [Q(i,16) for i in range(1,17)]+[Q(2),Q(3)]:
    for J in (5,8,13,16):
        x=sum((-1)**k*v**(2*k)*Q(comb(2*k+1,k-1),factorial(2*k)*2**(2*k+1)) for k in range(1,J+1))
        # Uniform (hence coefficient) tail <= sum v^(2j)/(2j)! for j>J.
        geometric=v*v/((2*J+3)*(2*J+4)); assert geometric<1
        rad=v**(2*J+2)/factorial(2*J+2)/(1-geometric)
        assert x+rad<0
        ct+=1
print("Independent exact n=3 coefficient enclosures:",ct)
