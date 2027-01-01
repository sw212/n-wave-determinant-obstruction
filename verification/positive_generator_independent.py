"""Independent exact regressions; no external modules or reliance on the first checker."""
from fractions import Fraction as Q
from itertools import product

def atan_pair(q):
    S = sum(((-1)**k*q**(2*k+1)/(2*k+1) for k in range(32)),Q(0))
    return S,S+q**65/65
# tan(2 arctan(1/3))=3/4, tan(2 arctan(1/3)+arctan(1/7))=1.
lo1,hi1=atan_pair(Q(1,3));lo2,hi2=atan_pair(Q(1,7))
pl,pu = 4*(2*lo1+lo2),4*(2*hi1+hi2)
tl,tu = pl**2/72,pu**2/72
dl,du = 6*tl,6*tu
cl = (Q(3,2)-du/4)/(3-Q(3,2)*dl)
cu = (Q(3,2)-dl/4)/(3-Q(3,2)*du)
assert 0<cl<=cu<dl<du<1
assert Q('2.31770615029730') < 2/(1-tl) <= 2/(1-tu) < Q('2.31770615029732')
assert Q('2.72917539881076') < 2/cu <= 2/cl < Q('2.72917539881078')

tot=floors=0
for hist in product(range(3),repeat=6):
    n=len(hist);mass=sum(hist)
    if not mass:continue
    h=[Q(n*v,mass) for v in hist];A=sum(x*x for x in h)/n
    # directly integrate 2F(1-F) on each cell by Simpson's exact rule
    C=P=Q()
    for b in h:
        f=P;g=P+b/n;m=(f+g)/2
        C+=(f*(1-f)+4*m*(1-m)+g*(1-g))/(3*n);P=g
    assert P==1
    for m in range(2,n+1):
        d=Q(m,n)
        J=d/n*sum(sum(h[r::m])**2 for r in range(m))
        autoc=A+Q(2,n)*sum(h[j]*h[j+k] for k in range(m,n,m) for j in range(n-k))
        assert J==d*autoc and J>=1
        # The cost X=2pi Delta is rational here; amax takes worst allowed value.
        if A+C<3 and J<3:
            candidate=(3-A-C)/(3-J)
            for X in (Q(0),Q(1,20),Q(1,3),Q(7,8)):
                amax=J-1+X/d
                if candidate<=d and amax<2 and 3-A-C>X:
                    c=(3-A-C-X)/(2-amax)
                    assert 0<c<=candidate
                    floors+=1
        tot+=1
print(f'{tot} exact periodized histogram comparisons; {floors} signed gap-charge elimination checks.')
print('Independent rational arctangent enclosures confirm both constants and the strict test c_ell < ell.')
