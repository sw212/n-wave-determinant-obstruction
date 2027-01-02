"""Independent S39 replay, standard Python. The adjacent certificate supplies
only the trial coefficients, integer witness, certified box and target numbers.
This replay checks the kernel against integer distance sums directly, the
slope against the differentiated correlation including all seven jump atoms
and the saddle estimates by a separate scalar evaluation. No data downloads."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F
from bisect import bisect_right
from math import comb,isqrt
from operator import mul
from functools import reduce
with redirect_stdout(StringIO()):
    z=run_path(str(Path(__file__).with_name('verify.py')))
N=z['N']; n=F(N); xs=z['f']; v=z['qd']; E=z['E']; polys=z['p']; w=z['ww']
lo,hi=z['lo'],z['hi']; H,S=z['H'],z['S']; M=z['M']; tau=z['tau']; J=z['j0']
def dot(a,b):return sum(map(mul,a,b))/N
def centered(v):
    mu=sum(v)/N
    return [t-mu for t in v]
def Kdirect(v,den):
    vs=[int(t*den) for t in v]
    assert all(t*den==s for t,s in zip(v,vs))
    out=[]
    for i,vi in enumerate(vs):
        u=sum((i-j)*vs[j] for j in range(i))+sum((j-i)*vs[j] for j in range(i+1,N))
        out.append(F(3*u+vi,3*den*N**2))
    return out
def shift(v,j):
    k=int(N*j); assert k==N*j and k>=N//2
    return v[k:]+[F(0)]*(2*k-N)+v[:N-k]
Kf=Kdirect(xs,10**7*N); Kv=Kdirect(v,10**10)
assert Kf==z['kc'](xs) and Kv==z['kc'](v)
def lin(*pieces):return [sum(c*x for (c,arr),x in zip(pieces,row)) for row in zip(*(v for c,v in pieces))]
nd=centered(lin((-2,Kv),(-3*M,v),(M,shift(v,H))))
gd=lin((2*(J-1)+1/J-1,v),(2*J,shift(v,J)),(1-1/J,shift(v,H)))
assert nd==z['nd'] and gd==z['gd']
Qf=lin((1,Kf),(z['d'],xs),(z['a'],shift(xs,H)),(z['b'],shift(xs,S)))
res=centered(lin((1,gd),(-tau,nd),(-1,Qf)))
SS=2*dot(xs,lin((1,gd),(-tau,nd)))-dot(xs,Qf);assert SS==z['ss']
# Differentiate R(j) as an integral against the zero-extended measure dp(x+j).
# Integrate the smooth term by direct monomial convolution on each physical piece.
def value(x):
    if not 0<x<1:return 0
    k=bisect_right(E,x)-1
    assert x not in E
    return sum(c*((x-E[k])/w[k])**r for r,c in enumerate(polys[k]))
def coeff(p,u,d):
    return [sum(c*comb(r,i)*u**(r-i)*d**i for r,c in enumerate(p) if r>=i) for i in range(len(p))]
atoms=[polys[0][0]]+[p[0]-sum(h) for h,p in zip(polys,polys[1:])]+[-sum(polys[-1])]
def slope(j):
    R=F(0);der=sum(d*value(x-j) for x,d in zip(E,atoms))
    for k,m in enumerate(polys):
        for l,p in enumerate(polys):
            a=max(E[k],E[l]-j); b=min(E[k+1],E[l+1]-j)
            if a>=b:continue
            u=coeff(m,(a-E[k])/w[k],(b-a)/w[k])
            t=coeff(p,(a+j-E[l])/w[l],(b-a)/w[l])
            pd=[r*c/w[l] for r,c in enumerate(p) if r]
            h=coeff(pd,(a+j-E[l])/w[l],(b-a)/w[l])
            for i,uu in enumerate(u):
                R+=(b-a)*uu*sum(tv/(i+x+1) for x,tv in enumerate(t))
                der+=(b-a)*uu*sum(hv/(i+x+1) for x,hv in enumerate(h))
    return -j*j*(z['n0']+2*R+2*j*der)+z['alpha0']
for i in range(18):
    t=F(i,17); j=lo+(hi-lo)*t
    b=sum(v*comb(17,r)*t**r*(1-t)**(17-r) for r,v in enumerate(z['num']))
    assert slope(j)==b
for j in [lo,hi]:
    assert all(abs(j-(a-b))>0 for a in E for b in E)
# Reassemble independent inexact-to-continuum budget; choose directed integer roots.
def sqrt_lo(x):return F(isqrt((x*10**28).numerator//(x*10**28).denominator),10**14)
def sqrt_hi(x):return sqrt_lo(x)+F(1,10**14)
R=z['eps']; d=1/n; rho=F('0.00000000005'); dm=F('5e-16'); mhi=z['mhi']; op=F('.000014'); L=F('3.78'); U=F('1.281'); TV=F('5.868')
err=R+rho; L0=min(L*d/2,sqrt_hi(z['n0']-dot(v,v)+2*rho*(F('1.001')+rho))); fn=sqrt_hi(dot(xs,xs))
nl=2*((1+2*mhi)*err+d*L0/2+2*dm*F('1.025'))*fn
ne=2*((1+2*mhi)*(err+L0)+d*F('1.001')/2+2*dm*F('1.025'))
delta=max(hi-J,J-lo); jt=sum(b*b for b in atoms)
dn=2*delta*(3+1/lo**2)
t1=dn+4*hi*TV*delta
t2=dn*F('1.025')+4*hi*min(sqrt_hi(U*TV*delta),L*delta+sqrt_hi(jt*delta))
ge=2*(err+L0)/lo+t2
gl=2*err*fn/lo+t1*max(map(abs,xs))
rs=sqrt_hi(dot(res,res))+ge+abs(tau)*ne+(op+d/2)*fn
ef=(abs(dot(xs,nd))+nl)/(sqrt_lo(dot(nd,nd))-ne)
es=2*(gl+abs(tau)*nl)+op*fn**2
assert rs==z['rr'] and ef==z['ec'] and es==z['costerr']
assert rs<F('.01310') and ef<F('.000028') and es<F('.000726')
assert z['Dlo']==SS-es-2*rs*ef-3*ef**2 and z['Dhi']==SS+es+rs**2/F('.039')
# The disjoint atom intervals, all multipliers, and both endpoint certificates
# are checked across their complete rational parameter boxes, not just at a mesh.
assert delta<min(b-a for a,b in zip(E,E[1:]))
assert F('.06874')<z['clo']<z['chi']<F('.06988')
assert (F('.06988')-F('.06874'))/F('.06874')<F('.0166')
for j in [lo,hi]:
    order=[S-j,j-H,1-j,j+1-S-H]
    assert 1-S<order[0]<order[1]<order[2]<order[3]<S-H
print('Direct convolution: two vectors, 4,840,000 cell coefficients each (integer accumulation).')
print('Differentiated smooth-plus-atomic correlation: 18 exact identities determine the full degree-17 numerator.')
print('Independent saddle budgets and outward coefficient endpoints agree exactly.')
