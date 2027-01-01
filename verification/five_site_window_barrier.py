from fractions import Fraction as R
from math import factorial
from functools import lru_cache
# Global closed-cell lower bounds for the cosine transform and weighted blocks.
Z=10**25; h=R(1,256); n=16384
def ceildiv(x,y):return -((-x)//y)
def sincos(x,odd):
    # directed scaled absolute terms for Taylor series, signs applied after rounding
    a=x.numerator; b=x.denominator
    L=a*Z//b if odd else Z; U=ceildiv(a*Z,b) if odd else Z
    lo=0; hi=0
    for j in range(48):
        if j%2==0: lo+=L;hi+=U
        else:lo-=U;hi-=L
        den=b*b*(2*j+odd+1)*(2*j+odd+2)
        L=L*a*a//den;U=ceildiv(U*a*a,den)
    # First omitted absolute term suffices since terms decrease from here.
    assert a*a < b*b*(97+odd)*(98+odd)
    return R(lo-U,Z),R(hi+U,Z)
def kbound():
    v=R(1,2)
    s=lambda j:sum(((-v)**i/factorial(2*i+1) for i in range(j+1)),R(0))
    c=lambda j:sum(((-v)**i/factorial(2*i) for i in range(j+1)),R(0))
    return s(9)/c(10),s(10)/c(9)
km,kp=kbound()
q=[]
scale=10**9
for i in range(n):
    l=i*h;u=l+h;t=(l+u)/2
    if u<=3:
        # b is a probability density, even and decreasing on [0,1/2].
        # At least half the mass has |v|<=1/4. Over t<=3,
        # cos(t*v)>0 globally and exceeds 1-(3/4)^2/2 on the inner half.
        bound=R(1,2)*(1-R(3,4)**2/2)
    else:
        sm,sp=sincos(t/2,1);cm,cp=sincos(t/2,0)
        z=[2*(t*s/k-c)/(t*t-2) for s in (sm,sp) for c in (cm,cp) for k in (km,kp)]
        bound=max(R(0),max(R(0),min(z),-max(z))-h/8)
    v=bound*bound*scale;q.append(v.numerator//v.denominator)
# All boxes are closed, including at the upper face; using cell i for its
# entire closed interval avoids a separate measure-zero argument.
T=[q]
while len(T[-1])>1:
    old=T[-1];T.append([min(old[2*j],old[2*j+1]) for j in range(len(old)//2)])
@lru_cache(None)
def rmin(lo,hi):
    hi=min(hi,n)
    assert 0<=lo<hi
    j=0;ans=scale
    while lo<hi:
        if lo&1:ans=min(ans,T[j][lo]);lo+=1
        if hi&1:hi-=1;ans=min(ans,T[j][hi])
        lo//=2;hi//=2;j+=1
    return ans

# Site index pairs, in the order (01,02,03,04,12,13,14,23,24,34).
from itertools import combinations
pairs=list(combinations(range(5),2))
def prove(a,ww,dd):
    # ww/300 is the pair charge; dd/10^6 is the per-gap penalty.
    assert len(ww)==10 and len(dd)==4 and min(ww)>0 and min(dd)>0
    assert a*10**6 <= 64*min(dd)*scale
    assert all(sum(ww[k] for k,(i,j) in enumerate(pairs) if j-i==h)<=600 for h in range(1,5))
    seen=en=aff=maxd=0;worst=10**100; stack=[((0,)*4,(n,)*4,0)]
    while stack:
        lo,hi,d=stack.pop();seen+=1; maxd=max(maxd,d)
        pen=sum(z*u for z,u in zip(dd,lo))*scale
        need=a*256*10**6
        if pen>=need:aff+=1;continue
        qq=sum(w*rmin(sum(lo[i:j]),sum(hi[i:j])) for (i,j),w in zip(pairs,ww))
        gap=qq*256*10**6+300*(pen-need)
        if gap>=0:en+=1;worst=min(worst,gap);continue
        axis=max(range(4),key=lambda j:hi[j]-lo[j]);mid=(lo[axis]+hi[axis])//2
        if hi[axis]-lo[axis]<=1:raise ArithmeticError((lo,hi,float((pen+qq*256*10**6/300)/(256*10**6*scale))))
        p=list(lo);p[axis]=mid;r=list(hi);r[axis]=mid
        stack.extend([(tuple(p),hi,d+1),(lo,tuple(r),d+1)])
    assert 2*(en+aff)==seen+1
    print(a,ww,dd,'visited',seen,'energy leaves',en,'span leaves',aff,'max depth',maxd)
if __name__=='__main__':
    prove(7500000,[150,200,300,600,150,200,300,150,200,150],[200]*4)
    prove(7800000,[120,192,300,600,180,216,300,180,192,120],[155,243,243,155])

# Method limitation by an actual finite probability law on real five-site configurations.
# sincos and km,kp bound the exact Fourier integral at these fixed rational points.
def q_upper(t):
    sm,sp=sincos(t/2,1);cm,cp=sincos(t/2,0)
    return max(abs(2*(t*s/k-c)/(t*t-2)) for s in (sm,sp) for c in (cm,cp) for k in (km,kp))**2
s,l,theta=R(129,20),R(249,20),R(7,10)
E=s+(l-s)*theta/4
U=2*sum((1-h*theta/4)*q_upper(h*s)+(h*theta/4)*q_upper((h-1)*s+l) for h in range(1,5))
ll=R(1,2)+1/kp
cbar=R(20000,23891)
assert U<R(211302,10**8)
assert cbar*(2-U)>3-ll and cbar*E<2*R('3.14')
assert all(R('2.38910')<2*(2-a)/(3-ll-2*R('3.14')*B) for a,B in [(R('0.0075'),R('0.0008')),(R('0.0078'),R('0.000796'))])
print('PASS: five configurations, mean gap 15/2; E[T] < 0.00211302; localization ceiling gives 2/c >= 2.38910.')

# Arbitrary finite-window barrier: Parseval for b0 on the unit interval.
Alo=R(1,4)+1/(2*kp)+1/(2*kp**2); Ahi=R(1,4)+1/(2*km)+1/(2*km**2)
lu=R(1,2)+1/km
assert 1<Alo<Ahi<R('1.01')<ll<lu<R('1.36')
assert R('2.38430130970678')<2*(3-Ahi)/(3-ll)<2*(3-Alo)/(3-lu)<R('2.38430130970680')
print('PASS: all-window fixed-kernel Parseval barrier lies strictly between 2.38430130970678 and 2.38430130970680.')
