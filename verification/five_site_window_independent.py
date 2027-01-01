"""Independent exact proof: normalized moments, scaled Horner enclosure, 16 equal children."""
from fractions import Fraction as R
from math import factorial
from itertools import product,combinations
from functools import lru_cache
G=256; N=64*G; S=10**62; D=10**11; J=76
def ceildiv(x,y):return -((-x)//y)
def ceil(x):return ceildiv(x.numerator,x.denominator)
def moment(j):
    u=sum((R((-1)**k,2**k*factorial(2*k)*(2*j+2*k+1)) for k in range(25)),R())
    return u-R(1,2**25*factorial(50)*(2*j+51)),u
mlo,mhi=moment(0)
ms=[]
for j in range(J+1):
    l,r=moment(j);ms.append((int(S*l/mhi),ceil(S*r/mlo)))
err=ceil(R(32**(2*J+2)*S,factorial(2*J+2)))
def transform(t):
    x=t.numerator**2; y=4*t.denominator**2
    l,r=ms[-1]
    for j in range(J-1,-1,-1):
        den=y*(2*j+1)*(2*j+2)
        l,r=ms[j][0]-ceildiv(x*r,den),ms[j][1]-(x*l//den)
    return l-err,r+err
def make_table():
    q=[]
    for i in range(N):
        l,r=transform(R(2*i+1,2*G))
        z=max(0,(8*G)*max(l,-r)-S)
        q.append(z*z*D//((8*G*S)**2))
    t=[q];w=1
    while 2*w<=N:
        last=t[-1];t.append([min(x,y) for x,y in zip(last,last[w:])]);w*=2
    return t
def prove(t,a,weights,penalty):
    # 'a', 'penalty' are in units of one millionth, weights in units of 1/300.
    pairs=list(combinations(range(5),2))
    assert all(sum(ww for ww,(i,j) in zip(weights,pairs) if j-i==h)<=600 for h in range(1,5))
    assert 64*min(penalty)>a
    @lru_cache(None)
    def minimum(l,r):
        r=min(r,N);assert 0<=l<r
        k=(r-l).bit_length()-1
        return min(t[k][l],t[k][r-(1<<k)])
    todo=[((0,0,0,0),N)];seen=passed=spans=0
    while todo:
        lo,w=todo.pop();seen+=1
        loss=G*a-sum(v*g for v,g in zip(penalty,lo))
        if loss<=0:spans+=1;continue
        pos=0
        for (i,j),ww in zip(pairs,weights):
            y=sum(lo[i:j]);pos+=ww*minimum(y,y+(j-i)*w)
        if pos*(10**6*G)>=300*D*loss:passed+=1;continue
        assert w>1, (lo,w)
        u=w//2
        todo.extend((tuple(a+b for a,b in zip(lo,delta)),u) for delta in product((0,u),repeat=4))
    assert 15*seen+1==16*(passed+spans)
    print('16-child cover: a=',a,'nodes=',seen,'energy=',passed,'span=',spans)
def auxiliary():
    # Independent formula for A: cos^2(w/sqrt2) = (1+cos(sqrt2*w))/2.
    H=sum((R((-2)**i,factorial(2*i+1)) for i in range(25)),R())
    A=((1+H-R(2**25,factorial(51)))/(2*mhi**2),(1+H)/(2*mlo**2))
    C=sum((R((-1)**i,2**i*factorial(2*i)) for i in range(25)),R())
    lam=(R(1,2)+(C-R(1,2**25*factorial(50)))/mhi,R(1,2)+C/mlo)
    def atan(w):
        h=sum(((-1)**z*w**(2*z+1)/(2*z+1) for z in range(31)),R())
        return h-w**63/63,h
    p,x=atan(R(1,5)); y,z=atan(R(1,239));pi=(16*p-4*z,16*x-4*y)
    assert 1<A[0]<A[1]<R('1.01')<lam[0]<lam[1]<R('1.36')
    s=R(129,20); ell=R(249,20);theta=R(7,10); c0=R(20000,23891)
    configs=[((s,)*4,1-theta)]+[(tuple(ell if i==j else s for j in range(4)),theta/4) for i in range(4)]
    assert sum(prob for _,prob in configs)==1
    assert all(sum(g[j]*p for g,p in configs)==R(15,2) for j in range(4))
    upper={}
    for i,j in combinations(range(5),2):
        upper[i,j]=sum(prob*(R(max(map(abs,transform(sum(g[i:j])))),S)**2) for g,prob in configs)
    U=2*sum(max(v for (i,j),v in upper.items() if j-i==h) for h in range(1,5))
    assert U<R('0.00211302') and c0*(2-U)>3-lam[0] and c0*R(15,2)<2*pi[0]
    Flo=2*(3-A[1])/(3-lam[0]);Fhi=2*(3-A[0])/(3-lam[1])
    assert R('2.384301309706785')<Flo<Fhi<R('2.384301309706788')
    for a,d,lo,hi in [('0.0075','0.0008','2.389842137591391','2.389842137591395'),('0.0078','0.000796','2.389446297372027','2.389446297372031')]:
        bl=2*(2-R(a))/(3-lam[0]-2*pi[0]*R(d));bh=2*(2-R(a))/(3-lam[1]-2*pi[1]*R(d))
        assert R(lo)<bl<=bh<R(hi)
    print('Exact rational moment/5-configuration replay; finite-window Parseval floor, both slope enclosures, charge ceilings PASS.')
if __name__=='__main__':
    auxiliary();table=make_table()
    prove(table,7500,[150,200,300,600,150,200,300,150,200,150],[200]*4)
    prove(table,7800,[120,192,300,600,180,216,300,180,192,120],[155,243,243,155])
