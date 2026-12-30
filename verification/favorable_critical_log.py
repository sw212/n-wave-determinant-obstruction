#!/usr/bin/env python3
from fractions import Fraction
from itertools import combinations_with_replacement
from math import exp,log,pi,ceil,log1p
from bisect import bisect_right
# Scalar ratio in cell-integral comparison (entirely exact).
n=0
for D in range(1,121):
 for u in [Fraction(D*i,19) for i in range(20)]:
  assert (1+D)/(1+D-u)<=1+u;n+=1
print(n,'exact excess-cell comparison inequalities.')
# Independent check of open endpoint correspondence for k and all relative starts.
xs=[2,3,7,11,12,19,23,47,53,61,63,87,91,93,139,200]
n=0
for i in range(9):
 for q in range(5):
  x=xs[i]+Fraction(q,5)*(xs[i+1]-xs[i])
  for k in range(5):
   D=xs[i+k+1]-xs[i];R=xs[i+k+1]-x
   for L in (R-Fraction(1,3),R,R+Fraction(1,3)):
    assert (sum(x<z<x+L for z in xs)<=k)==(R>=L)
    assert D-(x-xs[i])==R;n+=1
print(n,'endpoint/open-window waiting-time equivalences.')
# Vary increasing dyadic levels without creating or asserting an optimal spectrum.
n=0
for j in range(60,641,4):
 logX=j*log(2); X=2**j; m=int(X/(2*logX));P=X/m;q=round(P/(2*pi))
 for b in (.2*log1p(logX),log1p(log1p(logX)),4*log1p(logX)):
  bj=min(b,logX/4)
  G=logX+log(2)-bj+2
  ordinary=(P-G)/(q-1)
  assert 1<ordinary<7 and q>5
  assert abs(G+(q-1)*ordinary-P)<1e-10
  assert G-1>logX+log(2)-bj
  # m e^G/X^2 = (m/X)*2e^2 exp(-bj)
  assert (m/X)*2*exp(2)*exp(-bj)<=exp(2)*exp(-bj)/logX*(1+1e-12)
  assert m/(2*X)>=.20/logX;n+=1
print(n,'sparse-tile width, empty-start, and exponential budget comparisons.')
print('Method barrier only: these synthetic atoms are not an optimizer or a spectral representation.')
# Independent rational pointwise upper bounds for normalized cell integrands:
# e^-u <= (1+u/J)^-J, since (1+u/J)^J <= e^u.
from math import factorial
n=0
for k in range(6):
 for d in (1,5,27,82):
  for s in (2,17,113):
   for j in range(19):
    u=Fraction(d*j,19)
    ratio=((1+d)/(1+d-u))**(2*k)*(s/(s+u))**2
    assert ratio <= (1+u)**(2*k)
    assert ratio/(1+u/16)**16 <= (1+u)**(2*k)/(1+u/16)**16
    n+=1
assert all(sum(Fraction(factorial(p),factorial(j)) for j in range(p+1)) == (1 if p==0 else 1+p*sum(Fraction(factorial(p-1),factorial(j)) for j in range(p))) for p in range(17))
print(n,'rational normalized-cell integrand majorants; 17 integral normalization recurrences.')
# Count spans crossing a boundary when special blocks meet or alternate.
n=0
for mode in ((0,0),(0,1),(1,0),(1,1)):
 gaps=[]
 for active in mode:
  for period in range(3):
   gaps += [71 if active else 6]+[5]*42
 for k in range(15):
  for i in range(len(gaps)-k):
   c=sum(a==71 for a in gaps[i:i+k+1])
   assert c<=1 and sum(gaps[i:i+k+1]) <= (71+6*k if c else 6*(k+1));n+=1
print(n,'cross-period and cross-block fixed-span comparisons.')
