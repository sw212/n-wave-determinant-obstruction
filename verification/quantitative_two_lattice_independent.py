"""Independent exact tests for S14; Python standard library only."""
from fractions import Fraction as Q
from itertools import product

def atan_inv(n):
    k=24
    s=sum((Q((-1)**j, n**(2*j+1)*(2*j+1)) for j in range(k)),Q(0))
    return (s,s+Q(1,n**(2*k+1)*(2*k+1)))
l5,h5=atan_inv(5); l239,h239=atan_inv(239)
lo=16*l5-4*h239; hi=16*h5-4*l239
tl=lo*lo/72; th=hi*hi/72; e=Q(1,100000); eta=Q(1,1000); d=Q(9,10)
assert (Q(894,1000)-hi*hi/12)**2>e/(2*eta*(1-eta))
# u=sqrt(tail energy) satisfies u^2 <= K+H*u. Test the positive root directly.
u=Q(22,1000); H=Q(86,10000)
assert H*H>e/tl and (u*u-H*u)**2>Q(32,9)*eta**3/tl>0 and u>H
assert d*(1+4*u)<Q(98,100)
assert (1-tl)/Q(101,100)<min(d,1-th-e/2)
assert Q('2.317719579779618')<2/(1-tl-e/2)<2/(1-th-e/2)<Q('2.317719579779621')

nf=nq=0
for hist in product(range(3),repeat=7):
    n=len(hist); s=sum(hist)
    if not s: continue
    for k in (4,5,6):
        folded=[sum(hist[i::k]) for i in range(k)]
        A=sum(x*x for x in hist)
        R=sum(x*y for x,y in zip(hist,hist[k:]))
        assert sum(x*x for x in folded)==A+2*R
        nf+=1
        for frac in [Q(1,7),Q(1,5),Q(1,4)]:
            # Work in unit cells [i,i+1] and integer mass. Each cell has
            # constant density h and squared-density integral h * cell mass.
            cut=s*frac; prev=0; L=Q(0); U=Q(0); cm=Q(0)
            for x in hist:
                if x:
                    mass=max(Q(0),min(Q(prev+x),s-cut)-max(Q(prev),cut))
                    cm+=mass; L+=mass/x; U+=x*(x-mass)
                elif cut<prev<s-cut:
                    L+=1
                prev+=x
            assert cm==s-2*cut and 0<=L<=n and 0<=U<=A
            if L<k:
                assert R*R<=4*A*U
                nq+=1
print(nf,'exact direct folding/overlap agreements;')
print(nq,'fractional-cell central-quantile and tail comparisons;')
print('Machin constant enclosure and positive quadratic-root test PASS.')
