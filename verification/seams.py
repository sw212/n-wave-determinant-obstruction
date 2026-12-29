"""Section 22 ingredient checks. Standard library; no oracle for arithmetic zeros."""
import cmath
import itertools
import math
from fractions import Fraction as Q


def evaluate_derivative(c, x, n=0):
    return sum(
        c[k] * (math.factorial(k) // math.factorial(k - n)) * x ** (k - n)
        for k in range(n, len(c)))


def multiply(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def solve(a, b):
    m = [r[:] + [v] for r, v in zip(a, b)]
    for i in range(len(b)):
        j = next(k for k in range(i, len(b)) if m[k][i])
        m[i], m[j] = m[j], m[i]
        t = m[i][i]
        m[i] = [x / t for x in m[i]]
        for k in range(len(b)):
            if k != i:
                t = m[k][i]
                m[k] = [x - t*y for x, y in zip(m[k], m[i])]
    return [row[-1] for row in m]


# Finite analogue only. A polynomial cannot stand in for the bounded infinite-strip interpolant.
base = multiply(multiply([0, 1], [Q(1,4), 0, 1]), multiply([1,0,1], [1,0,1]))
nodes = [(Q(1,2), 2), (Q(1), 1), (Q(2), 3), (Q(13,4), 1)]
jets = [(x, j) for x, m in nodes for j in range(m)]
basis = [[Q(0)]*(2*i) + base for i in range(len(jets))]
coeff = solve([[evaluate_derivative(h,x,j) for h in basis] for x,j in jets],
              [Q(j == 0) for x,j in jets])
p = [Q(0)] * len(basis[-1])
for c,h in zip(coeff, basis):
    for j,v in enumerate(h):
        p[j] += c*v
assert all(p[j] == 0 for j in range(0,len(p),2))
for x,j in jets:
    for sign in (-1,1):
        assert evaluate_derivative(p,sign*x,j) == (sign if j == 0 else 0)
# At z=i*t, powers/equivalent derivatives have a common factor i^(1-j) for odd p.
def at_ix(t, n):
    return sum(p[k] * (math.factorial(k)//math.factorial(k-n)) *
               (-1)**((k-1)//2) * t**(k-n) for k in range(max(1,n),len(p),2))
assert all(at_ix(t, 0) == 0 for t in (Q(-1),Q(-1,2),Q(1,2),Q(1)))
assert all(at_ix(t, 1) == 0 for t in (Q(-1),Q(1)))
print("PASS exact signed Hermite model: 14 reflected real jet conditions; mass zeros and double pole zeros")

# Finite nonabelian group check. Quarter-turn Fourier phases make the transform/reversal exact.
group = list(itertools.permutations(range(3)))
def inv(g):
    return tuple(g.index(i) for i in range(3))
def rep(g):
    return [[int(g[j] == i) for j in range(3)] for i in range(3)]
def transform(samples, frequency):
    return [[sum(v * (1j)**((frequency*t)%4) * rep(inv(g))[i][j] for t,g,v in samples)
             for j in range(3)] for i in range(3)]
up = [(1,group[1],2), (-1,group[2],3), (2,group[3],5)]
down = [(-t,inv(g),v) for t,g,v in up]
for k in range(4):
    a,b,c = transform(up,k), transform(down,k), transform(up,-k)
    for i,j in itertools.product(range(3), repeat=2):
        assert b[i][j] == a[j][i].conjugate()
        assert c[i][j] == a[i][j].conjugate()
h,k = group[1],group[2]
assert tuple(h[k[i]] for i in range(3)) != tuple(k[h[i]] for i in range(3))
print("PASS exact finite nonabelian fixture: signed conjugation, reversed block adjunction, noncommuting labels")

# Independent quadrature on the real profiles, not just substitution in the transform formula.
def simpson(vals, a, b, n):
    step = (b-a)/n
    return (vals(a)+vals(b)+sum((4 if i%2 else 2)*vals(a+i*step) for i in range(1,n)))*step/3
def fhat(z):
    return math.pi/cmath.cosh(math.pi*z/2)
def what(z):
    return -(z*z+0.25)*math.sqrt(math.pi)*cmath.exp(-z*z/4)
for gamma,mu,nu,U,V in [(0.8,2,3,0.001,-0.002),(1.25,0.5,5,-0.004,0.001),(2,4,1,0.003,0.003)]:
    c,d=math.log(nu/mu),math.pi/(2*gamma)
    scale=math.sqrt(mu*nu)/(fhat(0.5j).real*math.cosh(d/2))
    def profile(s):
        h=scale*(1/math.cosh(s-c-d)+1/math.cosh(s-c+d))/2
        w=what(gamma).real
        psi=(4*s*s-2.25)*math.exp(-s*s)
        dpsi=(12.5*s-8*s**3)*math.exp(-s*s)
        return h + U/w*psi - V/(gamma*w)*dpsi
    for z, expected in [(0.5j,mu),(-0.5j,nu),(gamma,U+1j*V),(-gamma,U-1j*V)]:
        estimate=simpson(lambda s: profile(s)*cmath.exp(1j*z*s),-90,90,5760)
        assert abs(estimate-expected)<1e-10
    assert min(profile(j/16)*math.exp(abs(j/16)) for j in range(-1200,1201))>0
print("PASS numerical profile quadrature: three asymmetric mass pairs, 12 transform tests (<1e-10), positive sampled tails")
# Time derivative fixture: H_13=0 but H_12 H_23 contributes with opposite signs.
a=[1,3,8]
v=Q(2,7)
H=[[0,v,0],[v,0,v],[0,v,0]]
H2=[[sum(H[i][k]*H[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
comm=[[(a[i]-a[j])*H2[i][j] for j in range(3)] for i in range(3)]
assert H[0][2] == 0 and (comm[0][2],comm[2][0]) == (-Q(4,7),Q(4,7))
print("PASS exact three-width interaction: selected zero 13 packet has nonzero signed nonlinear velocity")
print("Scope: finite ingredients only; no zero computation, infinite interpolation, nonlinear existence or six-site proof by test.")
