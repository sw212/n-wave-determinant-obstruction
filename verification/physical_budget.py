"""Finite algebra and independent scalar quadrature for Sections 40-43 (stdlib)."""
from fractions import Fraction as F
from math import asin, atan, cos, exp, pi, sin, sqrt, tan

def coef(xs, k):
    # Interpolate at 0,...,len(xs)-1 in the monomial basis.
    out = F(0)
    for i, y in enumerate(xs):
        p = [F(1)]
        for j in range(len(xs)):
            if j != i:
                row = [F(0)] * (len(p)+1)
                for h, q in enumerate(p):
                    row[h] -= j*q
                    row[h+1] += q
                p = [x/(i-j) for x in row]
        out += y*p[k]
    return out

# Top eigenvalue has a two-dimensional doublet; its first-order splitting
# is scalar. Recover the second-order Schur determinant by separately
# evaluating the full degree-six characteristic polynomial.
def schur():
    checks = 0
    for l,d in [(9,3), (5,4), (16,0)]:
        for p,q in [(0,2),(-1,3),(2,2)]:
            for r,s,v in [(2,0,-1),(-2,3,4),(1,2,5)]:
                for z in [-3,0,2,5]:
                    vals = []
                    for t in range(7):
                        lam = l+2*t+z*t*t
                        a,b,c = lam-l-2*t-r*t*t,-s*t*t,-p*t
                        e,f,g = lam-l-2*t-v*t*t,-q*t,lam-d+t-3*t*t
                        vals.append(a*e*g+2*b*c*f-a*f*f-e*c*c-g*b*b)
                    left = coef(vals,4)
                    gap=F(l-d)
                    right=gap*((z-r-p*p/gap)*(z-v-q*q/gap)-(s+p*q/gap)**2)
                    assert left==right
                    checks+=1
    print('Repeated-top-space Schur coefficient, exact rational checks:',checks)

def boundary():
    # Circle cap |A|/pi=(sin^2 theta)/(2-sin^2 theta). Work with
    # rational half-angle parameter and c^2 satisfying c^4-6c^2+1=0.
    # Normalize the squared modulus denominator by c^2:
    # |1+c^2 w^2|^2/c^2 = 6+2 cos(2 theta).
    n=0
    for j in range(-45,46):
        q=F(j,11); s=2*q/(1+q*q); co=(1-q*q)/(1+q*q)
        d=(6+2*(co*co-s*s))
        assert 4*s*s/d==s*s/(2-s*s)
        for b in [F(1,4),F(1,2),F(3,4)]:
            p=(1-b*b)/(1-2*b*co+b*b)
            pm=(1-b*b)/(1+2*b*co+b*b)
            assert p+pm==2*(1-b**4)/((1-b*b)**2+4*b*b*s*s)
            n+=1
    print('Boundary cap and paired Poisson kernel, exact rational checks:',n)

def num():
    # Integrate by parts so the endpoint logarithm disappears. The
    # primitive of P_b + P_{-b} has a closed form with two arctangents.
    def deficit(b,y):
        ell=asin(sqrt(2)*y/sqrt(pi+y*y))
        q0=2*(1+b*b)/(1-b*b)
        a=(1+b)/(1-b)
        def integrand(s):
            if s==0: return 2*q0
            u=tan(s/2)
            prim=2*(atan(a*u)+atan(u/a))
            return prim*4*cos(s)/(sin(s)*(2-sin(s)**2))
        n=64
        su=integrand(0)+integrand(ell)
        for i in range(1,n): su+=(4 if i%2 else 2)*integrand(ell*i/n)
        return su*ell/(3*n*pi)
    checks=0
    for b in (.2,.5,.75):
        q0=2*(1+b*b)/(1-b*b)
        q2=-b*(1+b)/(1-b)**3+b*(1-b)/(1+b)**3
        l=sqrt(2/pi)
        a1=2*q0*l/pi
        a3=l**3*(2*q2/9-q0/18)/pi
        c3=25*a1**3/24+a3
        for z in (.004,.002,.001,.0005):
            # Solve the exact scalar threshold for x/M at z=sqrt(M/R).
            h=1.
            for _ in range(12):
                h=exp(deficit(b,z*sqrt(h)))
            measured=(h-1-a1*z-a1*a1*z*z)/z**3
            assert abs(measured-c3)<3*z*max(1,abs(c3))*a1
            assert abs(h-exp(deficit(b,z*sqrt(h))))<3e-15
            checks+=1
    print('Independent one-pair outer-cap solves through cubic order:',checks)
    print('Finite regression only; the infinite-spectrum endpoint and norm results are analytic.')

if __name__=='__main__':
    schur();boundary();num()
