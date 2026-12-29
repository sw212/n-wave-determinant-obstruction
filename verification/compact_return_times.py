"""Finite algebra checks for the rational-time identity; not the measure theorem."""
from fractions import Fraction as F
from math import gcd
from cmath import exp
a,c,d=2.4,-.7,3
n=0
for s in (-.45,.3,.75):
    for h in (-.36,0,.24,.87):
        for p in range(1,8):
            for q in range(1,8):
                if gcd(p,q)!=1: continue
                t=s
                u=t*p/q
                k_t=h*exp(1j*d*t*h)
                k_u=h*exp(1j*d*u*h)
                assert abs(k_u**q*h**p-k_t**p*h**q)<3e-15
                n+=1
print("Sampled compact-transform power identities:",n)
n=0
for h in range(1,16):
    for v in range(0,2*h+1): # range allowed by k(z) k(-z) = h(z)^2
        if v==h: continue
        for p in range(1,10):
            for q in range(1,10):
                if gcd(p,q)!=1:continue
                u=F(h)+F(p,q)*(v-h)
                assert (u.denominator==1)==((v-h)%q==0)
                n+=1
print("Coprime divisor constraints (exact):",n)
n=0
for m in range(1,10):
    for left in range(2*m+1):
        for right in range(2*m+1):
            if left==right:continue
            allowed={F(k-left,right-left) for k in range(2*m+1)}
            assert len(allowed)==2*m+1 and {F(0),F(1)}<=allowed
            for frac in allowed:
                assert (left+frac*(right-left)).denominator==1
            n+=1
print("Injectivity and bounding of rational affine return grids:",n)

# Section 54: exact trigonometric polynomial checks using rational coordinates
# (cos x,sin x). No zeta ordinates, theta values, or empirical zero spacings
# are used in the analytic proof.
def data(C,S,u,v,w,y):
    C2,S2=C*C-S*S,2*C*S
    return (1+u*C+v*C2, w*S+y*S2, -u*S-2*v*S2, w*C+2*y*C2)
n=0
for j in range(-12,13):
    t=F(j,7); C,S=(1-t*t)/(1+t*t),2*t/(1+t*t)
    for u,v,w,y in [(2,-1,1,3),(-1,F(1,2),-2,1),(0,0,1,0),(-1,0,0,1)]:
        A,B,Ap,Bp=data(C,S,u,v,w,y)
        Am,Bm,Apm,Bpm=data(C,-S,u,v,w,y)
        for c in [F(i,3) for i in (-4,-1,2,5)]:
            hprime=-S*(1+4*C) # h=cos x+cos(2x)
            D=A*Bp-B*Ap-c*hprime*(A*A+B*B)
            Dm=Am*Bpm-Bm*Apm+c*hprime*(Am*Am+Bm*Bm)
            assert D-Dm==-2*c*hprime*(A*A+B*B)
            if A:
                quotient_derivative=(Bp*A-B*Ap)/(A*A)
                assert D==(A*A+B*B)*(quotient_derivative/(1+(B/A)**2)-c*hprime)
            n+=1
print("Phase derivative and even/odd separation fixtures (exact):",n)

# Intervals between distinct consecutive hits in one uncut component give
# distinct Rolle points. All masks of cuts for up to 12 ordered nodes.
n=0
for nodes in range(1,13):
    for mask in range(1<<(nodes-1)):
        blocks=[1]
        for i in range(nodes-1):
            if mask&(1<<i): blocks.append(1)
            else: blocks[-1]+=1
        adjacent=sum(b-1 for b in blocks)
        assert adjacent==nodes-1-mask.bit_count() and len(blocks)==1+mask.bit_count()
        n+=1
print("Rolle interval partition counts (exact):",n)
