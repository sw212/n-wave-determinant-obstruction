"""Direct exact polynomial proof; no sampling/interpolation or helper module imports.
Cells carry degree-seven coefficients in their local unit coordinate. For every
ordered pair, integrate p_i(x)p_k(x+j) between its affine endpoints in x.
The returned polynomials have physical variable j, not a rescaled node index.
"""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from functools import lru_cache

def add(*rows):
    return [sum((p[i] for p in rows if i < len(p)), Q(0)) for i in range(max(map(len,rows)))]
def scale(p,k): return [v*k for v in p]
def mul(p,q):
    r=[Q(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for k,y in enumerate(q): r[i+k]+=x*y
    return r
def prim(p): return [Q(0)]+[v/(i+1) for i,v in enumerate(p)]
def aff(p,a,b):
    return [sum((p[k]*comb(k,i)*a**(k-i)*b**i for k in range(i,len(p))),Q(0)) for i in range(len(p))]
def ev(p,x):
    r=Q(0)
    for v in p[::-1]:r=r*x+v
    return r
def bern(p,a,b):
    v=aff(p,a,b-a)
    assert len(v)<=18
    return [sum(v[k]*Q(comb(i,k),comb(17,k)) for k in range(min(i+1,len(v)))) for i in range(18)]
def moment(p):return sum(prim(p))
def raw_moment(p):return sum(prim(mul(p,p)))
h,s=Q(1,2),Q(23,25); E=[Q(0),1-s,s-h,h,h+1-s,s,Q(1)]
local=[list(map(Q,l.split())) for l in Path(__file__).with_name('s31polys.txt').read_text().splitlines()]
cells=list(zip(E,E[1:])); dx=[b-a for a,b in cells]
mass=sum(w*moment(p) for w,p in zip(dx,local));local=[scale(p,1/mass) for p in local]
n=sum(w*raw_moment(p) for p,w in zip(local,dx));cdf=C=Q(0)
for p,w in zip(local,dx):
    A=add([cdf],scale(prim(p),w))
    C+=2*w*(moment(A)-raw_moment(A))
    cdf=sum(A)
assert cdf==1 and n<Q('1.05') and n+C<3
global_p=[aff(p,-a/(b-a),1/(b-a)) for (a,b),p in zip(cells,local)]
@lru_cache(None)
def endpoint(i,k,L,t):
    # Evaluate the antiderivative at x = L + t*j, t=0 or -1.
    z=[Q(0)]*16
    for A,x in enumerate(global_p[i]):
        for B,y in enumerate(global_p[k]):
            for e in range(B+1):
                m=A+B-e+1; v=x*y*comb(B,e)/m
                for d in range((m if t else 0)+1):
                    z[d+e]+=v*comb(m,d)*L**(m-d)*t**d
    return z
@lru_cache(None)
def overlap(mid):
    z=[Q(0)]*16
    for i,(l,r) in enumerate(cells):
        for k,(a,b) in enumerate(cells):
            lo=(l,0) if l>=a-mid else (a,-1)
            hi=(r,0) if r<=b-mid else (b,-1)
            if ev(hi,mid)>ev(lo,mid):
                z=add(z,endpoint(i,k,*hi),scale(endpoint(i,k,*lo),-1))
    return z
def J(mid):
    return [Q(0)]+add([n],scale(overlap(mid),2))
def foldat(j):
    # evaluation only at an endpoint of a smooth combinatorial region
    return ev(J(j),j)
j_h=foldat(h); mu=Q('.15737789554151');mm=Q('.15737789554043')
c=1-mu; u=1-mm; radius=Q('.000018');lam=Q('.14279053238086')
Z=Q('2.522e-10');g=Q('.04')
M1=(1-lam)*2+lam*(2*h*h+2*s*s)/(s-h)
assert Z**2>Q('6.356e-20') and g*radius>Z
assert g*radius**2-2*Z*radius>(3+3*M1)*(mu-mm)
assert 2/c>Q('2.3735432401044')>Q('2.3735432401017')
def verify(a,b,mode):
    mid=(a+b)/2
    assert not any(a<y-x<b for x in E for y in E)
    jp=J(mid)
    if mode=='below':
        assert h<a<=b<=c
        L=3*(1+mu*(1+b+b*b/(1-b)))
        num=add(scale([1,-1],C-mu*(3-n)),scale([0]+add([n],scale(jp,-1)),mu))
        den=1-a
    elif mode=='above':
        assert c<=a<=b<1
        L=Q(6)
        num=add(scale([-h,1],C+n-3*mu),scale([-c,1],-h*j_h),scale([0]+jp,h-c))
        den=b-h
    elif mode=='redundant':
        assert h<a<=b<c
        beta=c/h-1;H=c*(3-j_h)-3+n+C
        num=add([0]+add([3-n-C-3*u],scale(jp,u)),scale([u,-1],H/beta))
        L=3*(2+2*u*b+(u/a-1)*(2+2*h*c)/beta)
        den=b
    else: raise ValueError(mode)
    B=bern(num,a,b);m=min(B)/den
    assert len(B)==18 and den>0
    return m,L*radius,m-L*radius
def main():
    intervals=[('below','.730','.840','.00066440'),('below','.840',str(c),'.01613095'),
       ('above',str(c),'.9194','.00008829'),('above','.921','.999','.00001271'),
       ('redundant','.502','.580','.00019434'),('redundant','.580','.718','.00031524')]
    for mode,a,b,limit in intervals:
        lo,err,v=verify(Q(a),Q(b),mode);assert v>Q(limit)
        print(mode,a,b,'certified margin above',limit,'(display)',float(v))
    print('108 exact Bernstein coefficients; each from a symbolic antiderivative.')
if __name__=='__main__':main()
