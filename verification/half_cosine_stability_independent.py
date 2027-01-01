"""S15 independent checks. All integrals and comparisons use rational arithmetic."""
from fractions import Fraction as F
from itertools import product

def bins(edges, counts):
    integral=sum(v*(r-l) for l,r,v in zip(edges,edges[1:],counts))
    return [(l,r,v/integral) for l,r,v in zip(edges,edges[1:],counts)]
def mean(rows):
    return sum(h*(r*r-l*l)/2 for l,r,h in rows)
def shift(rows, x):
    return [(l+x,r+x,h) for l,r,h in rows]
def segments(rows):
    xx=sorted({x for l,r,v in rows for x in (l,r)})
    return [(l,r,sum(v for a,b,v in rows if a<=l and r<=b)) for l,r in zip(xx,xx[1:])]
def direct_abs(rows):
    # Antiderivative in each variable: d_x d_y (-|x-y|^3 / 6) = |x-y|.
    return sum(f*g*(abs(b-c)**3+abs(a-d)**3-abs(a-c)**3-abs(b-d)**3)/6
               for a,b,f in rows for c,d,g in rows)
def folded(rows,period):
    pieces = []
    for a,b,v in rows:
        for i in range(a//period, b//period+1):
            l,r=max(a-i*period,0),min(b-i*period,period)
            if l<r:
                pieces.append((l,r,v))
    return sum((r-l)*v*v for l,r,v in segments(pieces))
def overlap(rows,d):
    return sum(f*g*max(0,min(b,e-d)-max(a,c-d)) for a,b,f in rows for c,e,g in rows)

cnt=folds=0
for w in product(range(1,4),repeat=4):
    x=bins([F(0),F(1,10),F(3,8),F(2,3),F(1)],w)
    for k in range(1,5):
        y=bins([F(0),F(1,7),F(2,5),F(4,5),F(1)],[F(k),F(1),F(2),F(5-k)])
        y=shift(y,mean(x)-mean(y))
        signed=x+[(a,b,-h) for a,b,h in y]
        rows=segments(signed)
        # Integrate the linear primitive by endpoint Simpson, not the pair formula.
        z=F(0); first=F(0); square=F(0)
        for l,r,h in rows:
            e=z+(r-l)*h
            first+=(r-l)*(z+e)/2
            square+=(r-l)*(z*z+(z+e)**2+e*e)/6
            z=e
        assert z==first==0 and direct_abs(signed)==-2*square
        cnt+=1
        L=rows[-1][1]-rows[0][0]
        for ratio in [F(5,9),F(2,3),F(7,8)]:
            p=L*ratio
            A=sum((r-l)*h*h for l,r,h in rows)
            R=overlap(rows,p)
            assert A+2*R==folded(rows,p) and 2*abs(R)<=A
            folds+=1
def atan(z):
    a=sum((-1)**i*z**(2*i+1)/(2*i+1) for i in range(46))
    return a,a+z**93/93
a,b=atan(F(1,2)); c,d=atan(F(1,3))
p,P=4*(a+c),4*(b+d)  # atan(1/2)+atan(1/3)=pi/4
t,T=p*p/72,P*P/72
l,L=6*t,6*T
k=t-(1+L/2)**2/(2*p*p)
u=1-L-L/(300*k)
assert k>F('0.03618') and 1+L/2<2*l
assert u>0 and (1-t)/(1+u/2)<F('0.822')<min(l,1-T-F(1,600))
assert F('2.32219128114270083') < 2/(1-t-F(1,600)) < 2/(1-T-F(1,600)) < F('2.32219128114270085')
print(f'{cnt} nonuniform true-mean translations: exact two-variable interaction = -2 times primitive energy.')
print(f'{folds} signed non-grid folds: direct periodization = A + 2R; all disjoint-slice bounds pass.')
print('Independent arctangent intervals certify kappa, both lattice regimes and 2.32219128114270083 < floor < 2.32219128114270085.')
