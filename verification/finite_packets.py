"""Finite-product lift fixtures for Section 23 (standard library only)."""
import cmath
import itertools
import math
from fractions import Fraction as Q

# Build L_r exactly and check the factors protecting the mass moments.
def mul(p, q):
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def val(p, x):
    y = 0
    for a in reversed(p):
        y = y*x+a
    return y


gammas = [Q(4,5), Q(3,2), Q(21,10)]
L = []
for r, g in enumerate(gammas):
    row = [Q(1)]
    for j, h in enumerate(gammas):
        if j != r:
            row = mul(row, [-h*h/(g*g-h*h), 1/(g*g-h*h)])
    L.append(row)
    assert [val(row, h*h) for h in gammas] == [int(j == r) for j in range(len(gammas))]
    assert val(mul(row,[Q(1,4),1]),Q(-1,4)) == 0
print("PASS exact cardinal polynomials: 9 real-node constraints and 3 protected mass factors")

# Q8 x C4 has all 20 irreducible blocks (16 scalar, four dimension two).
# Quarter-turn roots and small integer coordinates give exact Gaussian-integer
# operations in the complex built-in: magnitudes of every sum/product are
# far below 2**53. In the Fourier identity compare before division by |G|.
group = list(itertools.product((-1,1), range(4), range(4)))
labels = [(q, u, v) for q,u,v in itertools.product(range(4),range(2),range(2))]
labels += [(q,2,2) for q in range(4)]
rho = [
    [[1,0],[0,1]],
    [[1j,0],[0,-1j]],
    [[0,1],[-1,0]],
    [[0,1j],[1j,0]],
]


def pi(label, g):
    q,u,v = label
    sign,basis,t = g
    phase = 1j ** ((q*t)%4)
    if u == 2:
        return [[phase*sign*x for x in row] for row in rho[basis]]
    return [[phase * (-1)**(u*(basis in (1,3)) + v*(basis in (2,3)))]]


def dagger(mat):
    return [[x.conjugate() for x in row] for row in zip(*mat)]


def inverse_fourier(blocks, g):
    return sum(len(Z)*sum(rep[i][j]*Z[j][i]
                          for i,j in itertools.product(range(len(Z)),repeat=2))
               for label,Z in blocks.items() for rep in [pi(label,g)])


def forward_raw(values, matrices):
    n = len(matrices[0])
    return [[sum(v * m[j][i].conjugate() for v,m in zip(values,matrices))
             for j in range(n)] for i in range(n)]


target_vectors, label_values = [], []
for r in range(len(gammas)):
    blocks = {}
    for t,label in enumerate(labels):
        n = 1 if label[1] != 2 else 2
        blocks[label] = [[complex((3*r+t+i-2*j)%7-3, (r+2*t-i+3*j)%9-4)
                          for j in range(n)] for i in range(n)]
    values = [inverse_fourier(blocks,g) for g in group]
    for label,Z in blocks.items():
        matrices = [pi(label,g) for g in group]
        result = forward_raw(values,matrices)
        conjugate = forward_raw([v.conjugate() for v in values],
                                [[[v.conjugate() for v in row] for row in matrix]
                                 for matrix in matrices])
        assert result == [[len(group)*v for v in row] for row in Z]
        assert conjugate == [[v.conjugate() for v in row] for row in result]
    target_vectors.append(blocks)
    label_values.append(values)
assert sum(len(Z)**2 for Z in blocks.values()) == len(group)
print("PASS exact group synthesis: 96 complex coordinates over 3 frequencies, all 20 Q8 x C4 irreps including quaternionic and conjugate pairs")

# Real profile quadrature with derivatives formed independently using
# (d/ds)(P(s)e^(-s^2))=(P'(s)-2sP(s))e^(-s^2).
def add(p,q,scale=1):
    out = [Q(0)]*max(len(p),len(q))
    for i,v in enumerate(p):
        out[i] += v
    for i,v in enumerate(q):
        out[i] += scale*v
    return out


def diff_gaussian(p):
    return add([k*p[k] for k in range(1,len(p))],[0]+list(p),-2)


def what(z):
    return -(z*z+0.25)*math.sqrt(math.pi)*cmath.exp(-z*z/4)


def fhat(z):
    return math.pi/cmath.cosh(math.pi*z/2)


templates = []
for r,Lr in enumerate(L):
    d = [Q(-9,4), Q(0), Q(4)]
    p = []
    for c in Lr:
        p = add(p,d,c)
        d = [-t for t in diff_gaussian(diff_gaussian(d))]
    v = [-t/gammas[r] for t in diff_gaussian(p)]
    templates.append((p,v,what(float(gammas[r])).real))


def simpson(fn, a, b, n):
    step=(b-a)/n
    return (fn(a)+fn(b)+sum((4 if i%2 else 2)*fn(a+i*step)
                            for i in range(1,n)))*step/3


mu,nu=1.25,3.75
c=math.log(nu/mu)
ds=[math.pi/(2*float(g)) for g in gammas]
K=math.sqrt(mu*nu)/(fhat(0.5j).real*math.prod(math.cosh(d/2) for d in ds))
shifts=[c+sum(v*d for v,d in zip(signs,ds)) for signs in itertools.product((-1,1),repeat=len(ds))]


def baseline(s):
    return K*sum(1/math.cosh(s-t) for t in shifts)/len(shifts)


def templ(s, tpl):
    p,v,W=tpl
    weight=math.exp(-s*s)/W
    return float(val(p,s))*weight, float(val(v,s))*weight


# Collect numerical integrals independently from the closed transform formulas.
zs = [0.5j,-0.5j]+[sign*float(g) for g in gammas for sign in (1,-1)]
n=5760
base_vals=[simpson(lambda s: baseline(s)*cmath.exp(1j*z*s),-90,90,n) for z in zs]
tpl_vals=[[(simpson(lambda s: templ(s,t)[0]*cmath.exp(1j*z*s),-90,90,n),
            simpson(lambda s: templ(s,t)[1]*cmath.exp(1j*z*s),-90,90,n))
           for t in templates] for z in zs]
epsilon=1e-5
for i,z in enumerate(zs):
    got = [base_vals[i]+epsilon*sum(label_values[r][j].real*u+label_values[r][j].imag*v
                                  for r,(u,v) in enumerate(tpl_vals[i]))
           for j in range(len(group))]
    if i<2:
        assert all(abs(v-[mu,nu][i])<1e-10 for v in got)
    else:
        r=(i-2)//2
        expected=label_values[r] if i%2==0 else [v.conjugate() for v in label_values[r]]
        assert all(abs(v-epsilon*w)<1e-10 for v,w in zip(got,expected))
        if i%2==0:
            for label,Z in target_vectors[r].items():
                mats=[pi(label,g) for g in group]
                block=forward_raw(got,mats)
                assert all(abs(v/len(group)-epsilon*w)<1e-10
                           for a,b in zip(block,Z) for v,w in zip(a,b))
# Positive sampled tails of the actual real combinations, not a positivity proof.
for j in range(-1200,1201):
    s=j/16
    b=baseline(s)
    ts=[templ(s,t) for t in templates]
    assert all((b+epsilon*sum(label_values[r][i].real*u+label_values[r][i].imag*v
                             for r,(u,v) in enumerate(ts)))>0 for i in range(len(group)))
print("PASS numerical finite-product profiles: 256 label/moment samples and 96 complex blocks/entries (<1e-10), positive sampled tails")
print("Scope: exact finite interpolation/synthesis and numerical ingredient tests; no infinite-level interpolation, uniform amplitude bound or nonlinear existence certification.")
