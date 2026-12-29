"""Finite arithmetic and exact multiplicity fixtures for §§34–35. No zero-finding."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import isqrt

def primes(n):
    return [p for p in range(2,n+1) if all(p%j for j in range(2,isqrt(p)+1))]
def legendre(a,p):
    t=pow(a,(p-1)//2,p)
    return -1 if t==p-1 else t

# Evaluate the (p/q) coefficient directly and through reciprocity in q.
# The two ring characters mod eight differ at 2, but do not cancel odd conductors.
qs=[q for q in primes(2400) if q>1000 and q%8 in (3,7)]
ps=[p for p in primes(97) if p!=2]
calls=0
for q in qs:
    assert legendre(2,q)==(-1 if q%8==3 else 1)
    for p in ps:
        rhs=(-1 if (p%4==3 and q%4==3) else 1)*legendre(q,p)
        for j in (1,2,3,4,5):
            assert legendre(p**j,q)==(rhs if j%2 else 1)
            calls+=1
print("Actual Legendre / reciprocal prime-power coefficients:",calls,"checks;",len(qs),"odd prime conductors in the two mod-eight classes.")

# Positive zeros gamma=2^{-j}; threshold=2^{-K}. All logged depths in base 2.
# Rational proof fixture for splitting off a saturated microscopic logarithm,
# bounding the extreme inverse moment, and counting both signs separately.
spectra=budgets=0
for js in combinations_with_replacement((0,1,2,3,7,13,23),4):
    gs=[F(1,2**j) for j in js]; n=len(gs)
    S2=sum(1/g**2 for g in gs)
    assert 1+1/min(gs)**2<=1+S2<=n*(1+1/min(gs)**2)
    for K in (1,3,5,11):
        a=[max(0,j-K) for j in js]
        num=sum(g<F(1,2**K) for g in gs)
        assert sum(js)==sum(a)+sum(min(j,K) for j in js)
        assert max(a)<=sum(a)<=num*max(a)
        for h in range(4):
            cost=2*sum(a)+(2*h-1)*max(a)
            assert cost>=sum(a)
            assert 2*sum(a)+(2*(h+1)-1)*max(a)-cost==2*max(a)
        for m in (0,2,4,6):
            for rho in (F(1,20),F(1,3)):
                test=m+sum(2*(1-rho) if j>K else F(0) for j in js)
                assert test>=m+2*(1-rho)*num
                assert (m>0)<=m//2
                budgets+=1
        spectra+=1
print("Exact synthetic spectral/microscopic cutoffs:",spectra,"; central and paired multiplicity fixtures:",budgets)

# Stieltjes summation by parts with rational cell masses: cap the first K
# kernel values and verify the exact discrepancy identity, including endpoints.
abel=0
for masses in combinations_with_replacement((0,1,2,3,5),5):
    for seq in (masses,tuple(reversed(masses))):
        for K in range(1,6):
            weights=[F(1,1+max(j,K)) for j in range(1,6)]
            increments=[F(m,1)-F(3,2) for m in seq]
            cumulative=[sum(increments[:j]) for j in range(1,6)]
            discrepancy=sum(w*d for w,d in zip(weights,increments))
            rhs=weights[-1]*cumulative[-1]+sum((weights[j]-weights[j+1])*cumulative[j] for j in range(4))
            assert discrepancy==rhs
            assert abs(discrepancy)<=weights[0]*max(map(abs,cumulative))
            abel+=1
print("Exact capped-kernel partial-summation and endpoint checks:",abel)
print("Finite checks only; no numerical certification of GRH, a one-level limit, or the density of polynomially small first positive zeros.")
