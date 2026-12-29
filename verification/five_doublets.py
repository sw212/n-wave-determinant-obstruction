#!/usr/bin/env python3
"""Exact finite checks for v0.1.2, manuscript 10-14 (stdlib; not the analytic proof)."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial


def mul(p, q):
    a = [Q(0)] * (len(p) + len(q) - 1)
    for i, u in enumerate(p):
        for j, v in enumerate(q):
            a[i + j] += u * v
    return a


def derivative(p):
    return [i * p[i] for i in range(1, len(p))]


def value(p, a):
    return sum(c * a**i for i, c in enumerate(p))


def residue(p, widths, pole_order, a):
    """Coefficient of (z-a)^(-1) of p(z)/q(z)^pole_order via local Taylor division."""
    den = [Q(1)]
    for b in widths:
        if b != a:
            for _ in range(pole_order):
                den = mul(den, [a - b, 1])
    out = []
    for j in range(pole_order):
        num = sum(p[i] * comb(i, j) * a**(i - j) for i in range(j, len(p)))
        out.append((num - sum(den[k] * out[j-k] for k in range(1, j+1))) / den[0])
    return out[-1]


def rank(rows):
    m = [list(map(Q, r)) for r in rows]
    n = len(m[0])
    piv = 0
    for col in range(n):
        idx = next((i for i in range(piv, len(m)) if m[i][col]), None)
        if idx is None:
            continue
        m[idx], m[piv] = m[piv], m[idx]
        d = m[piv][col]
        m[piv] = [x / d for x in m[piv]]
        for i in range(piv+1, len(m)):
            x = m[i][col]
            m[i] = [a-x*b for a,b in zip(m[i], m[piv])]
        piv += 1
    return piv


def scalar_residue():
    n = 0
    for widths in [(1,2,3,4,5), (1,2,4,8,16), (1,4,7,10,13), (2,3,5,7,11)]:
        q = [Q(1)]
        for a in widths:
            q = mul(q, [-a, 1])
        # P=1, z, z^2, z^3 and two-term positive cubics: all nonzero at positive widths.
        ps = [[Q(int(i == h or i == k)) for i in range(4)] for h,k in combinations(range(4),2)]
        ps += [[Q(int(i==k)) for i in range(4)] for k in range(4)]
        coeffs, mu = [], []
        for p in ps:
            pp = mul(p, p)
            dp = derivative(pp)
            coeffs.append(dp)
            # x^2 u/2 - x v = (-P^2 q' + P P' q)/(2q^4).
            x = mul(pp, derivative(q))
            y = mul(mul(p, derivative(p)), q)
            num = [(b-c)/2 for c,b in zip(x,y)]
            assert len(x)==len(y)
            mvec=[]
            for a in widths:
                actual=residue(num,widths,4,a)
                expected=residue(dp,widths,3,a)/12
                assert actual==expected
                mvec.append(actual)
                n += 1
            mu.append(mvec)
        assert rank(coeffs)==6
        c = [residue([Q(1)], widths, 2, a) for a in widths]
        assert any(c) and rank(mu)==rank(mu+[c])==4
        assert all(sum(r)==0 for r in mu+[c])
    print(f"special pencil: {n} exact residue identities; coefficient rank 6 and residue span rank 4 at 4 width tuples")


def waves():
    count = 0
    for widths in combinations(range(1,9),5):
        diffs = [(i,j) for i,j in combinations(range(5),2)]
        for i,j in diffs:
            speed=widths[i]+widths[j]
            rows=[[int(v==u)-int(v==w) for v in range(5)] for u,w in diffs if widths[u]+widths[w]!=speed]
            assert rank(rows)==4
            for k in set(range(5))-{i,j}:
                b=widths[i]+widths[k]; c=widths[k]+widths[j]
                for p in (-7,0,11):
                    l=Q((speed-c)*p,b-c); m=p-l
                    assert l+m==p and b*l+c*m==speed*p
                    count+=1
    # With physical labels i,j in the same block, the four-wave identity has one shortcut.
    a = [1,1,2,2,3,3,4,4,5,5]
    tests=0
    for i,j,k,l in permutations(range(10),4):
        if a[i]!=a[j] or len({a[i],a[k],a[l]})!=3: continue
        edges=[(i,k),(k,i),(i,l),(l,j)]
        contractions=[(s,v) for e1,e2 in permutations(edges,2) for (s,t),(u,v) in [(e1,e2)] if t==u and a[s]!=a[v]]
        assert contractions==[(k,l)]
        tests+=1
    print(f"transport: {count} split resonances, 560 unequal-speed edge spans of rank 4, {tests} four-wave shortcut lists")


def pauli_trace(word):
    # Encode a product by its Pauli index and the exponent of i (Gaussian integer arithmetic).
    axis = ''; k=0
    for other in word:
        if not axis: axis=other
        elif axis==other: axis=''
        else:
            k+=1 if axis+other in ('XY','YZ','ZX') else -1
            axis=next(i for i in 'XYZ' if i not in (axis,other))
    return (0,0) if axis else [(2,0),(0,2),(-2,0),(0,-2)][k%4]


def spins():
    for w in ('XXXYZ','XXYXZ'):
        sh=0
        for ids in combinations(range(5),2):
            x=''.join(w[i] for i in ids)
            y=''.join(w[i] for i in range(5) if i not in ids)
            sh+=pauli_trace(x)[0]*pauli_trace(y)[1]
        if w=='XXXYZ': a,b=pauli_trace(w)[1],sh
        else: c,d=pauli_trace(w)[1],sh
    assert a==-c and b==3*d and a*d!=b*c
    spins={0:1}
    inv=[]
    for n in range(1,6):
        nxt=Counter()
        for j,v in spins.items():
            for k in range(abs(j-1),j+2): nxt[k]+=v
        spins=nxt; inv.append(nxt[0])
    assert inv==[0,1,1,3,6] and (inv[-1]+4)//5==2
    print(f"spin invariants at lengths 1..5: {inv}; two degree-5 cyclic evaluations (trace, shuffle)/i: {(a,b)}, {(c,d)}")


def partitions(n, low=2):
    if not n: yield ()
    for v in range(low,n+1):
        for rest in partitions(n-v,v):
            yield (v,)+rest


def costs_and_scaling():
    costs={}
    for r in range(2,11):
        if r<=6:
            # Series coefficient in a single doublet factor: at most S_r or B_r.
            single=lambda u:max(1,u-2)
            costs[r]=max(sum(single(u) for u in part) for part in partitions(r))
        else:
            # Local S_r plus products of lower coefficients of log F.
            costs[r]=max([1]+[sum(costs[u] for u in part) for part in partitions(r) if len(part)>=2])
    assert list(costs.values())==[1,1,2,3,4,4,5,5,6]
    cases=0
    for k in range(1,6):
        for n in range(1,8):
            groups=Counter(len(set(t)) for t in product(range(1,n+1),repeat=k) if all(a<=b for a,b in zip(t,t[1:])))
            assert all(groups[j]==comb(n,j)*comb(k-1,j-1) for j in range(1,k+1))
            cases+=1
        for w in range(k,30):
            pol=[Q(1)]
            for j in range(1,k+1):
                pol=mul(pol,[1-j,1])
                ident=[Q(0)]*(w-k)+[v/factorial(j) for v in pol]
                if len(ident)>10 and ident[10]:
                    assert 10<=w<=14 and w-k+1<=10<=w
    print(f"grade 2..10 upper costs: {list(costs.values())}; {cases} Chen period counts, degree-10 extraction restricted to weights 10..14")


if __name__=='__main__':
    if not __debug__: raise SystemExit('run without -O: asserts implement the checks')
    scalar_residue(); waves(); spins(); costs_and_scaling()
    print('PASS: exact finite checks (not a verification of the analytic theorems)')
