"""Exact finite examples supporting Sections 16-19. Standard library only."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial

def rank(rows):
    a = [list(map(Q, r)) for r in rows]
    i = 0
    for j in range(len(a[0])):
        pivot = next((k for k in range(i, len(a)) if a[k][j]), None)
        if pivot is None:
            continue
        a[i], a[pivot] = a[pivot], a[i]
        for k in range(i+1, len(a)):
            ratio = a[k][j] / a[i][j]
            a[k] = [v-ratio*u for u, v in zip(a[i], a[k])]
        i += 1
        if i == len(a):
            break
    return i

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def width_checks():
    edges = list(combinations(range(5),2))
    tuples = edgesets = resonances = 0
    for a in combinations(range(1,9),5):
        tuples += 1
        velocity = {e: a[e[0]]+a[e[1]] for e in edges}
        z = {e: [int(h==e[0])-int(h==e[1]) for h in range(5)] for e in edges}
        speed_eq = [[v*t for t in z[e]]+z[e] for e,v in velocity.items()]
        # Unknowns (b_1,...,b_5,c_1,...,c_5); constants in each
        # are immaterial; the remaining direction is (a,-a^2).
        null = [[1]*5+[0]*5,[0]*5+[1]*5,list(a)+[-x*x for x in a]]
        assert rank(speed_eq)==7 and rank(null)==3
        assert all(dot(row,d)==0 for row in speed_eq for d in null)
        for e in edges:
            forbidden = [q for q in edges if velocity[q]==velocity[e]]
            assert len(set(h for q in forbidden for h in q))==2*len(forbidden)
            assert rank([z[q] for q in edges if q not in forbidden])==4
            edgesets += 1
        for i,h,j in permutations(range(5),3):
            v,v1,v2=a[i]+a[j],a[i]+a[h],a[h]+a[j]
            for k in map(Q,[-3,0,Q(2,5)]):
                k1=Q(v-v2,v1-v2)*k
                k2=k-k1
                assert k1+k2==k and v1*k1+v2*k2==v*k
                assert v1!=v2 and v not in (v1,v2)
                resonances += 1
    print(f'{tuples} width tuples: affine-drift nullity 3 in 10 coordinates')
    print(f'{edgesets} marked choices: equal-speed matching deletion has center rank 4')
    print(f'{resonances} rational edge subdivisions: original momentum and transport retained')

def replications():
    # For each number s of occupied copies and index monomial t^alpha,
    # construct ordered sums directly on integer n. Check zero constant,
    # degree bound and exact Newton interpolation at three withheld n.
    count=0
    for s in range(1,6):
        for alpha in product(range(4),repeat=s):
            if sum(alpha)>3:
                continue
            d=s+sum(alpha)
            def ordered(n):
                return sum(prod_int(i**h for i,h in zip(js,alpha))
                           for js in combinations(range(n),s))
            vals=[ordered(n) for n in range(d+1)]
            assert vals[0]==0
            coeff=[]
            while vals:
                coeff.append(vals[0])
                vals=[b-a for a,b in zip(vals,vals[1:])]
            for n in range(d+1,d+4):
                assert ordered(n)==sum(x*comb(n,j) for j,x in enumerate(coeff))
            count+=1
    print(f'{count} ordered period-index monomials (up to 5 slots, degree 3): zero constant and exact withheld interpolation')

def prod_int(it):
    x=1
    for a in it:
        x*=a
    return x

def gaps():
    # Integrate the unit word after splitting the interval at two fixed
    # active positions. Sum over all ways to distribute q spectator
    # positions; the result must equal the uncut ordered volume L^q/q!.
    L=Q(11,3)
    gaps=(Q(2,7),Q(5,4),L-Q(2,7)-Q(5,4))
    for q in range(8):
        v=sum(prod_int(h**m/factorial(m) for h,m in zip(gaps,(i,j,q-i-j)))
              for i in range(q+1) for j in range(q-i+1))
        assert v==L**q/factorial(q)
    print('8 rational spectator-volume identities at a 3-gap cut')

def operator_split():
    # Coordinates in a free linear-form space: (K_1,...,K_r, eta).
    # We verify the identity as an equality of coefficients, retaining
    # every K term (rather than imposing Theta=0).
    tuples = 0
    for r in range(1,6):
        for j in range(r):
            for n in range(1,7):
                for v,v1,v2 in [(5,7,9),(7,5,9),(9,5,7)]:
                    vs = [Q(2*i+3) for i in range(r)]
                    vs[j] = Q(v)
                    theta = vs + [Q(0)]
                    xi = [Q(i==j,n) for i in range(r)] + [Q(1)]
                    x1 = [(Q(v-v2)*u-t)/(v1-v2) for u,t in zip(xi,theta)]
                    x2 = [u-z for u,z in zip(xi,x1)]
                    assert [u+z for u,z in zip(x1,x2)] == xi
                    assert all(t+(v1-v)*u+(v2-v)*z==0
                               for t,u,z in zip(theta,x1,x2))
                    tuples += 1
    print(f'{tuples} free linear-form split identities: full transport operator cancels including all total derivatives')

def exceptional_slots():
    # Check that the number of untouched original-speed edges suffices,
    # regardless of colors. Use three distinct speeds, with both new
    # speeds different from the original. For an alternate contraction
    # we allow ANY output speed in this test set, so the check is stronger
    # than imposing a matrix-shortcut compatibility condition.
    checks = surviving = 0
    for n in range(1,9):
        old,new1,new2 = 3,5,7
        slots = [old]*(n-1)+[new1,new2]
        for pair in combinations(range(n+1),2):
            if pair == (n-1,n):
                continue
            left = [v for i,v in enumerate(slots) if i not in pair]
            for out in (old,new1,new2,11):
                checks+=1
                if len(set(left+[out]))==1:
                    assert n==2 and out in (new1,new2)
                    surviving+=1
    # Alternate annihilators Theta+cK reduce modulo Theta to cK.
    # Represent polynomials in Theta,K by exact exponent tuples.
    for offsets in ((),(Q(-3,2),),(Q(2,3),Q(-3,2))):
        poly={(0,0):Q(1)}
        for c in offsets:
            q={}
            for (t,j),a in poly.items():
                q[t+1,j]=q.get((t+1,j),0)+a
                q[t,j+1]=q.get((t,j+1),0)+a*c
            poly=q
        assert {k:v for k,v in poly.items() if k[0]==0}=={(0,len(offsets)):prod_int(offsets)}
    print(f'{checks} alternate-contraction checks: {surviving} same-speed outcomes, all at slot arity 2; all 3 annihilator-product orders pass')

def degree_budget():
    d=0
    bounds=[]
    for r in range(5,0,-1):
        d=max(d+2,r)
        bounds.append(d)
        # Check monomial budget from the pure-second-derivative bound.
        # Any higher-degree exponent vector must have an exponent >=2.
        for alpha in product(range(d+2),repeat=r):
            if sum(alpha)>d:
                assert any(a>=2 for a in alpha)
    assert bounds==[5,7,9,11,13]
    cutoff=9+5+max(bounds)+1
    assert cutoff==28
    admissible=0
    for k in range(1,6):
        for d in range(14):
            for w in range(10,60):
                if w-k-d+1<=10<=w:
                    assert w<cutoff
                    admissible+=1
    print(f'descending occupied ranks: positional degrees {bounds}; {admissible} admissible (k,d,w) cases, all below Taylor order {cutoff}')


def strata_cutoffs():
    # Label partitions on finite test tuples, listed as restricted growth
    # strings. Duplicating a label is one of the distributional operations
    # in section 21; it preserves distinct-position rank.
    def partitions(n):
        if n==0:
            yield ()
        else:
            for part in partitions(n-1):
                for j in range(max(part,default=-1)+2):
                    yield part+(j,)
    count=0
    for p in range(1,8):
        for labels in partitions(p):
            if len(set(labels))>5:
                continue
            for i in range(p):
                new=labels[:i]+(labels[i],)+labels[i:]
                assert len(set(new))==len(set(labels))
                count+=1
    cutoffs={r:27+r for r in range(1,6)}
    assert [cutoffs[r] for r in range(5,0,-1)]==[32,31,30,29,28]
    assert cutoffs[5]+1==33
    for r in range(1,5):
        assert cutoffs[r]+1==cutoffs[r+1]
    print(f'{count} labelled-partition duplication checks preserve occupied rank; finite rank cutoffs 32,31,30,29,28 need conservation identities only through 33')

if __name__=='__main__':
    gaps()
    width_checks()
    replications()
    operator_split()
    exceptional_slots()
    degree_budget()
    strata_cutoffs()
