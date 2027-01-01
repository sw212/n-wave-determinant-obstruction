"""Finite audit of the estimates; no zero data, RH certification or asymptotic inference."""
from fractions import Fraction as Q
from itertools import product
from math import ceil, cos, e, floor, log, pi, sin, sqrt
from random import Random

# Exhaust all small quarter-cell point-price layouts and see how many cells
# contain a charged sliding radius-h/2 window. Changes occur at window
# boundary/point coincidences. Check endpoints and interiors separately.
# Integer coordinates in quarter-cell units (h=4).
positions = (-6, -4, -2, 0, 2, 4, 6)
cells = range(-3, 3)
layouts = windows = eq3 = sharp = 0
for prices in product((0, 1, 3), repeat=len(positions)):
    total = sum(prices)
    for threshold in (1, 3, 5):
        marked = set()
        for j in cells:
            left, right, mid = 4*j, 4*j+4, 4*j+2
            events = sorted({left, right} |
                            {u+k for u in positions for k in (-2,2) if left <= u+k <= right})
            # Twice the center coordinates for integer arithmetic.
            probes = {2*x for x in events} | {u+v for u,v in zip(events,events[1:])}
            for p in probes:
                local = sum(v for u,v in zip(positions,prices) if abs(2*u-p)<=4)
                windows += 1
                if local >= threshold:
                    marked.add(j)
                    assert sum(v for u,v in zip(positions,prices) if abs(u-mid)<=4) >= threshold
        assert threshold*len(marked) <= 3*total
        for u,v in zip(positions,prices):
            overlap = sum(abs(u-(4*j+2))<=4 for j in marked)
            assert overlap <= 3
            if v and overlap==3:
                eq3 += 1
        if total and threshold*len(marked)==3*total:
            sharp += 1
        layouts += 1
assert eq3 and sharp
print(f'PASS {layouts} exhaustive finite budget cases; {windows} closed-window probes; {eq3} three-cell contacts; {sharp} cases attain the factor three.')

# Nonuniform height weights, survivor averaging, compensated masks.
rng=Random(3177305)
weight = lambda x: log(e + abs(x))
avg = masks = many = 0
for d in (-1e12, -43, 0, 120, 1e9):
    for B in (4, 9.5, 23, 100):
        s=B+2; h=pi/(s-1)
        assert abs(pi/2-(B+.5)*h/2-pi/(4*(s-1))) < 1e-14
        assert 1/cos((B+.5)*h/2) < 3*s
        for x in (d, d+1, 0, 1900):
            samples=[(x+rng.uniform(-h/2,h/2), rng.randint(1,16), rng.uniform(0,3)**2)
                     for _ in range(20)]
            Et=sum(m*v for t,m,v in samples)
            mu=sum(m for t,m,v in samples)
            for t,_,_ in samples:
                assert weight(t) <= 2*weight(x)
                delta=abs(t-d); z=delta/4
                sinc=sin(z)/z if z else 1
                assert weight(d)*sinc**2 <= 5*weight(t)
            assert min(weight(t)*v for t,m,v in samples) <= 2*weight(x)*Et/mu
            avg+=1
        for n in (1,2,7,23,71):
            jlist = rng.sample(range(-10000,10001),n)
            distances=sorted(abs(j+.5)*h for j in jlist) # target subtraction analytically
            logP=0
            for i,dist in enumerate(distances,1):
                assert dist >= i*h/4
                theta=min(dist/(4*n),pi/2)
                many += theta==pi/2
                assert sin(theta)>=i*h/(8*pi*n)
                logP+=log(sin(theta))
            assert logP >= n*log(h/(8*pi*e))
            masks+=1
print(f'PASS {avg} nonuniform weighted survivor averages; {masks} adaptive masks, {many} capped factors; strict cosine margin and logarithmic transfer.')

# Dyadic price model and exact shell series multipliers. With k>=1, the
# exterior mass sum is <= C*T log(e+T)*4^-k independently of k, B, T:
# factor 2^j(l+j) times 2^(-2kj) and let l>=1.
shells=lower=jump=0
for p in range(1,22):
    X=2**p+2**(p//2)
    assert sum(2**j for j in range(X.bit_length())) <= 2*X
    for k in (1,2,3,7,20):
        ratio=Q(1,2**(2*k-1))
        for ell in (1,2,5,100):
            envelope = ell/(1-ratio)+ratio/(1-ratio)**2
            assert envelope<=4*ell
            cut=sum((ell+j)*ratio**j for j in range(25))
            assert cut<=envelope
            shells+=1
    for B in (4,7,31):
        T=max(32,X); k=B*T//4
        assert k>=B*T/8
        for j in range(11):
            assert Q(2*k,B*(2**j)*T)**(2 if k>0 else 0)<=Q(1,4*2**(2*j))
            lower+=1
for m in range(1,48):
    for offset in range(6):
        left=offset; center=Q(2*offset+m,2); right=offset+m
        assert right-left==m and right-center==center-left==Q(m,2)
        jump+=1
print(f'PASS {shells} exact dyadic tail envelopes; {lower} sinc bounds; {jump} multiplicity jump/half-weight checks.')
