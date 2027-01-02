"""Independent exact replay: cumulative distance and direct folded density.
No import from either interval checker. Everything asserted below is rational.
"""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from bisect import bisect_right
from ast import parse, Assign, literal_eval, Name
from math import comb
BASE=Path(__file__).resolve().parent
def getlit(path,name):
    return next(literal_eval(a.value) for a in parse((BASE/path).read_text()).body if isinstance(a,Assign) and any(isinstance(t,Name) and t.id==name for t in a.targets))
def ev(a,z):
    y=Q(0)
    for k in reversed(a): y=y*z+k
    return y
def integ(a,z):
    return z*ev([v/(i+1) for i,v in enumerate(a)],z)
@lru_cache(None)
def rule(d):
    # Closed Newton--Cotes via integration of cardinal Lagrange polynomials.
    x=[Q(i,d) for i in range(d+1)]; w=[]
    for j in range(d+1):
        a=[Q(1)]
        for k in range(d+1):
            if k!=j:
                b=[Q(0)]*(len(a)+1)
                for i,v in enumerate(a):b[i]-=x[k]*v/(x[j]-x[k]);b[i+1]+=v/(x[j]-x[k])
                a=b
        w.append(integ(a,1))
    assert all(sum(wj*z**i for z,wj in zip(x,w))==Q(1,i+1) for i in range(d+1))
    return list(zip(x,w))
def assemble(cs,edges):
    cs=[[Q(x,10**12) for x in row] for row in cs]; widths=[b-a for a,b in zip(edges,edges[1:])]
    mass=sum(dx*integ(p,1) for dx,p in zip(widths,cs)); cs=[[x/mass for x in p] for p in cs]
    a=[Q(0)];b=[Q(0)]
    for x,dx,p in zip(edges,widths,cs):
        a.append(a[-1]+dx*integ(p,1));b.append(b[-1]+dx*(x*integ(p,1)+dx*integ([Q(0)]+p,1)))
    assert a[-1]==1
    return cs,widths,a,b
def evalset(cs,edges,weights,m,full=True):
    p,ww,aa,bb=assemble(cs,edges);degree=len(cs[0])-1
    def ix(x):return bisect_right(edges,x)-1
    def val(i,x):
        return ev(p[i],(x-edges[i])/ww[i]) if 0<=i<len(p) else Q(0)
    # Exact quadrature of folded norm on its own physical base partition.
    def fold(s):
        cuts=sorted(set([Q(0),s]+[v for e in edges for v in (e,e-s) if 0<v<s]))
        ans=Q(0)
        for L,H in zip(cuts,cuts[1:]):
            mid=(L+H)/2; idx=[ix(mid),ix(mid+s)]
            for u,w in rule(2*degree):
                y=L+(H-L)*u;ans+=(H-L)*w*(val(idx[0],y)+val(idx[1],y+s))**2
        return s*ans
    n=C=z1=z2=Q(0)
    for j,(L,dx,poly) in enumerate(zip(edges,ww,p)):
        mid=L+dx/2
        shifts=[(s,t,ix(mid-s),ix(mid+s)) for s,t in weights]
        for u,w in rule(2*(degree+2)):
            x=L+dx*u; f=ev(poly,u)
            A=aa[j]+dx*integ(poly,u)
            A1=bb[j]+dx*(L*integ(poly,u)+dx*integ([Q(0)]+poly,u))
            n+=dx*w*f*f; C+=2*dx*w*A*(1-A)
            if full:
                K=2*x*A-2*A1+bb[-1]-x
                Z=K+m*sum(t*((1+s)*f-s*s/(1-s)*(val(i,x-s)+val(k,x+s))) for s,t,i,k in shifts)
                z1+=dx*w*Z;z2+=dx*w*Z*Z
    B=[3-n-s*(n-fold(s))/(1-s) for s,t in weights]
    zsq=z2-z1*z1
    return C,n,B,zsq,fold
h=Q(1,2);r=Q(21,25);q=Q(421,500)
def six(s):return [Q(0),1-s,s-h,h,h+1-s,s,Q(1)]
a=Q('.1047366046509'); b=Q('.0032914545559253'); v=Q('.1004954921208200')
main=[[int(x) for x in t.split()] for t in (BASE/'s29polys.txt').read_text().splitlines()]
sets=[
 ('S28',getlit('s28.py','coefs'),six(r),[(h,1-a),(r,a)],Q('.15728757614527'),Q('.15728757614531'),Q('.05')),
 ('S29',main,[Q(i,500) for i in range(501)],[(h,1-b-v),(r,b),(q,v)],Q('.157300453009052'),Q('.157300453009061'),Q('.04783'))]
for label,cs,edge,weights,m,upper,gap in sets:
    C,n,B,rs,fold=evalset(cs,edge,weights,m)
    mixed=sum(t*bs for (s,t),bs in zip(weights,B))
    bound=C-m*mixed-rs/gap
    assert rs>=0 and bound>0 and max(C-upper*bc for bc in B)<0
    assert n+C<3 and min(B)>0
    print(label,'exact signed-normalized residual squared',format(float(rs),'.12e'),'lower surplus',format(float(bound),'.12e'),'direct folds',*[format(float(fold(s)),'.12f') for s,t in weights])
# Deleting .84: reconstruct budgets directly without the candidate coefficient.
C,n,B,_,fold=evalset(getlit('check.py','oldcs'),six(q),[(h,Q(1,2)),(q,Q(1,2))],Q('.15730044'),False)
assert min(Q('.15730044')*b-C for b in B)>Q('.0000000038')
print('Deletion of .84: rational retained tests have minimum slack',format(float(min(Q('.15730044')*b-C for b in B)),'.12e'))
