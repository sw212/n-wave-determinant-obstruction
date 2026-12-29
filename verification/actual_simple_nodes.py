"""Finite fixtures for the successor proof. These are not a proof about infinitely many zeta nodes."""
from math import sin,pi,prod,ceil
from cmath import exp
from fractions import Fraction as Q

# Finite-rank displacements of the integer sine product. Compute removable
# integer values and shifted/full derivatives by independently usable formulas.
ncase=ncard=0
for shift in (0.21,0.07,0.013):
    t={0:shift*.4, 3:3+shift, -3:-3-shift,9:9-shift*.8,-9:-9+shift*.8}
    def P_int(k):
        if k not in t:return 0.
        return (-1)**k*(k-t[k])*prod((k-x)/(k-j) for j,x in t.items() if j!=k)
    def dP(n):
        if n not in t:return (-1)**n*prod((n-x)/(n-j) for j,x in t.items())
        z=t[n]
        return sin(pi*z)/(pi*(z-n))*prod((z-x)/(z-j) for j,x in t.items() if j!=n)
    def W(x):
        v=x*1.4/6
        return (sin(v)/v)**6 if v else 1.
    for k in (-9,-3,0,3,9,18):
        coeff=[]
        for n in range(-700,701):
            z=t.get(n,n)
            ell=P_int(k)/((k-z)*dP(n)) if z!=k else 1.
            coeff.append((z,ell*W(z-k)))
            ncard+=1
        for j in range(-10,11):
            u=j/10
            assert abs(sum(b*exp(1j*z*u) for z,b in coeff)-exp(1j*k*u))<1e-11
            ncase+=1
print("Regularized cardinal coefficients on finite-rank deformed sine products:",ncard)
print("Independent real-interval exponential reconstruction probes:",ncase)
# Explicit cubic-scale blocks have arbitrarily growing empty intervals and
# retain a fixed fraction of each block. Validate normalized one-per-index
# order, separation, displacement and fixed-index convergence at several scales.
def packet(n): # active integer at and following x in cubic bands
    j=max(0,int(n**(1/3))-2)
    while (j+1)**3<=n:j+=1
    lo=j**3;end=(j+1)**3
    return n if n<lo+(end-lo)//2 else end
nb=0
for delta in (32,128,512,2048):
    last=-delta
    for n in range(1,6001):
        # Model packing: nearest retained node, displaced and repaired by
        # minimum spacing to avoid repeated assignments in an empty block.
        y=packet(max(n*delta,last+max(2,delta//8)))
        assert y-last>=delta//8 and abs(y/delta-n)<=16*(n+1)**.75
        if n<=2: assert abs(y/delta-n)<=8*(n*delta)**(2/3)/delta
        last=y; nb+=1
print("Power-gap toy separated-subsequence checks (not zeta data):",nb)
# The even second spectral jet is independent of the normalized first sine
# signal; odd vanishing first derivative alone does not force this jet to zero.
from itertools import combinations
jet=errs=0
for f,g,h in combinations(range(1,19),3):
    def row(i,j):
        A=Q(j,j-i); B=Q(-i,j-i)
        assert A*i+B*j==0
        return (A+B,A*i*i+B*j*j)
    U,V=row(f,g),row(f,h)
    assert U[0]*V[1]-V[0]*U[1]==-f*(h-g)
    jet+=1
from math import cos
for k in (-1000,-9,-1,0,1,9,1000):
 for delta in (-.05,0,.05):
  u=2*pi*k+delta
  for m in range(1,10):
   R=m*.00005; v=R*R
   for lam in range(1,20):
    h=cos(lam*R); x=abs(u)*v
    z=abs(delta)+x*lam*lam/2
    rhs=z*z+v*lam*lam*z/2+x*R*R*lam**4/24
    assert abs(h*sin(u*h)-(delta-u*v*lam**2/2))<=rhs+2e-12
    assert abs(h*cos(u*h)-h)<=z*z/2+1e-12
    errs+=1
print("Exact invertible sine-test jet pairs:",jet)
print("Resonant target Taylor inequalities across time scales:",errs)

# These new fixtures test the two fragile comparisons independently of the
# reconstruction sum and of the one-node, two-point-law Taylor test above.
# All are finite internal consistency checks; none verifies a zeta density
# theorem, the infinite contour limit, or the value of the threshold R_0.
from itertools import product
from cmath import sin as csin
from math import exp as rexp, cosh
prod_checks=0
for tau in (0.23,0.08,0.019):
    t={0:tau, -2:-2-tau, 2:2+tau, 11:11-tau, -11:-11+tau}
    def p(z):
        return csin(pi*z)/pi*prod((z-new)/(z-old) for old,new in t.items())
    for n in (-5,-2,0,2,11,17):
        v=t.get(n,n)
        derivative=(p(v+1.e-6)-p(v-1.e-6))/(2.e-6)
        # Exact unshifted lattice background, divided by old factors, times
        # new defect factors (and removing its own factor at v).
        if n in t:
            bg=abs(csin(pi*(v+1j))/csin(pi*v))
            for old,new in t.items():
                bg/=abs((v-old+1j)/(v-old))
                if old!=n:bg*=abs((v-new+1j)/(v-new))
        else:
            bg=abs(csin(pi*1j)/pi)
            for old,new in t.items():
                bg*=abs((v-new+1j)/(v-new))/abs((v-old+1j)/(v-old))
        ratio=abs(p(v+1j)/derivative)
        assert abs(ratio/bg-1)<1.e-8
        prod_checks+=1
print("Shifted-zero reciprocal-derivative product checks:",prod_checks)

# Symmetric distributions need not be two-point or smooth. Verify real and
# imaginary remainders for three different shapes and many nonzero windings,
# including phases very near a resonance and at the cut between resonances.
mixture_checks=0
for R,weights,k,dlt,lam in product(
    (.0002,.015,.11),
    ((.1,.7,.2),(.34,.33,.33),(.85,.1,.05)),
    (-200,-1,0,7,120),(-2.9,-.024,0,.1,2.8),(.3,1,12,43)):
    radii=(0,R/3,R)
    h=sum(w*cos(lam*s) for w,s in zip(weights,radii))
    v=sum(w*s*s for w,s in zip(weights,radii))
    u=2*pi*k+dlt; x=abs(u)*v; bound=abs(dlt)+x*lam*lam/2
    assert abs(h*cos(u*h)-h)<=bound**2/2+1e-12
    assert abs(h*sin(u*h)-(dlt-u*v*lam*lam/2))<=bound**2+v*lam*lam*bound/2+x*R*R*lam**4/24+1e-12
    mixture_checks+=1
print("Moment estimates on distinct finite symmetric mixtures:",mixture_checks)

# The complementary large-phase estimate uses only positivity of the endpoint.
pointwise=0
for lam,s in product((.01,.25,1.2,11,98),(0,.01,-.1,.7,-1.9,7,19)):
    assert 1-cos(lam*s)<=4*lam**2*(cosh(s/2)-1)+1.e-12
    pointwise+=1
print("Far-from-resonance pointwise contact domination:",pointwise)
print("Scope: synthetic finite regression only; the zero count and uniform no-go use the analytic proof.")
