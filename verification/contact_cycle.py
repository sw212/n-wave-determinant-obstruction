"""Rigorous interval certificate and diagnostics for the two-active-tone branch.
Python 3 standard library only. Integer endpoints in units of 10^-30.
Taylor series certify the moments on each frequency mesh; grid points alone
would not certify a continuous frequency interval.
"""
from functools import lru_cache
from collections import Counter
Q=10**30
def unit(x):
    st=str(x); sign=-1 if st.startswith('-') else 1; st=st.lstrip('-')
    a,_,b=st.partition('.')
    assert len(b)<=30
    return sign*(int(a or '0')*Q+int((b+'0'*30)[:30]))
class B:
    def __init__(self,l,h=None):
        self.l=l;self.h=l if h is None else h
        assert self.l<=self.h
    def __add__(a,b):
        b=pt(b);return B(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __neg__(a):return B(-a.h,-a.l)
    def __sub__(a,b):return a+(-pt(b))
    def __rsub__(a,b):return pt(b)+(-a)
    def __mul__(a,b):
        b=pt(b); t=(a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h);return B(min(t)//Q,-((-max(t))//Q))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=pt(b);assert b.l*b.h>0
        return a*B((Q*Q)//b.h,-((-Q*Q)//b.l))
    def __repr__(a):
        scale=10**14;u=Q//scale
        def fmt(i):
            return ('-' if i<0 else '')+str(abs(i)//scale)+'.'+str(abs(i)%scale).zfill(14)
        return '['+fmt(a.l//u)+', '+fmt(-((-a.h)//u))+']'
def pt(t):return t if isinstance(t,B) else B(unit(t))
def box(l,h):return B(unit(l),unit(h))
def pos(x):return x.l>0
def neg(x):return x.h<0
def small(x,v):return max(abs(x.l),abs(x.h))<unit(v)
@lru_cache(None)
def val(x,k,imag):
    # int_0^1 (it)^k exp(i*x*t) dt with real (sinc) or imaginary (h) part.
    signx=-1 if x<0 else 1;X=abs(x); assert X<=31*Q and k>=0
    lo=hi=Q; l=h=0; N=144
    for n in range(N+1):
        m=(k+n)%4
        if m%2==imag:
            sign=(1 if m<2 else -1)*(signx if n%2 else 1)
            t=lo//(k+n+1); u=-((-hi)//(k+n+1))
            if sign>0:l+=t;h+=u
            else:l-=u;h-=t
        d=Q*(n+1)
        lo=lo*X//d;hi=-((-hi*X)//d)
    # Integrated complex exponential remainder <= |x|^(N+1)/(N+1)!.
    return B(l-hi,h+hi)
FINE=False
def f(x,k,imag):
    x=pt(x);m=(x.l+x.h)//2
    if not FINE:
        tick=Q//2000;m=((m+tick//2)//tick)*tick
    d=max(abs(m-x.l),abs(x.h-m));t=val(m,k,imag);err=(d+k+1)//(k+2)
    return B(t.l-err,t.h+err)
s=lambda x,k=0:f(x,k,0)
h=lambda x,k=0:f(x,k,1)
from math import sin,cos
def hull(x,y):return B(min(x.l,y.l),max(x.h,y.h))
def mid(x):return B((x.l+x.h)//2)
def meet(x,y):return B(max(x.l,y.l),min(x.h,y.h))
def contained(x,y):return y.l<x.l and x.h<y.h
def around(v,r):return B(v.l-r,v.h+r)
def sub(a,n):
    for i in range(n):yield B(a.l+(a.h-a.l)*i//n,a.l+(a.h-a.l)*(i+1)//n)
def center(L): # no floating-point estimate below is trusted
    l=(L.l+L.h)/(2*Q);sl=lambda x:sin(x)/x; hh=lambda x:(1-cos(x))/x
    def t(z):
        d=l-z;S=sl(d);q=(hh(l)-S*hh(z))/(1-S*S)
        return (sin(z)-hh(z))/z+q*(cos(d)-S)/d
    za,zb=2.1,2.65
    for _ in range(45):
        zm=(za+zb)/2
        if t(zm)>0:za=zm
        else:zb=zm
    return pt('%.14f'%((za+zb)/2))
def base(Z,L):
    d=L-Z;S=s(d);U=s(d,1);V=s(d,2);den=1-S*S;assert pos(den)
    q=(h(L)-S*h(Z))/den;p=h(Z)-q*S;G=h(Z,1)+q*U
    return S,U,V,den,q,p,G
def ders(Z,L):
    S,U,V,den,q,p,G=base(Z,L)
    M=h(Z,2)-q*V
    Fz=M+U*(p*U-S*G)/den
    Fl=V*q+U*(h(L,1)-p*U+S*q*U)/den
    return Fz,Fl
def full(L):
    midz=center(L); mz=around(midz,unit('.02')); z=mz
    # Interval Newton bracket existence via directed endpoint signs from MVT.
    # The first N strictly enters the working interval, sufficient also for
    # the strictly decreasing G to change sign across the interval.
    gg=base(midz,mid(L))[-1]
    for n in range(3):
        Fz,Fl=ders(z,L); assert neg(Fz),(z,L,Fz)
        gv=gg+Fl*(L-mid(L))
        N=midz-gv/Fz
        if not n:assert contained(N,mz),(N,mz)
        z=meet(N,z)
        if not (z.l<=midz.l<=z.h):  # MVT derivative needs convex hull with test center
            z=hull(z,midz)
    S,U,V,den,q,p,G=base(z,L)
    M=h(z,2)-q*V;H=den+p*U*U/M
    assert neg(M) and pos(H)
    qp=(h(L,1)-p*U+q*U*S-p*q*U*V/M)/H
    zp=(-U*qp-q*V)/M;pp=-S*qp-q*U
    T=h(L,1)-p*U
    Tp=h(L,2)-pp*U-p*V*(1-zp)
    return mz,z,p,q,qp,T,Tp
counts=Counter()
def certify(Y,fn,predicate,kind,depth=0):
    v=fn(Y);counts[kind]+=1
    if predicate(v):return
    if depth>16:raise ValueError((kind,Y,v))
    l,r=sub(Y,2)
    certify(l,fn,predicate,kind,depth+1);certify(r,fn,predicate,kind,depth+1)
def polar(L,z,p,q,after=False):
    # Tail: |y|/(|y|+z) differs from 1 by z/(|y|+z).
    sin0=lambda v: v*s(v) # sin; cos via 1-v*h(v)
    cos0=lambda v: 1-v*h(v)
    # expressions s(z)*z, 1-z*h(z) use interval bounds only
    ar=1-p*sin0(z)-q*sin0(L); ai=p*cos0(z)+q*cos0(L)
    W=p*z/(20+z)+q*L/(20+L)
    assert pos(1-W) and neg(ar*ar+ai*ai-(1-W)*(1-W)),(L,z,p,q,ar,ai,W)
    def R(y,k):return h(y,k)-p*s(y-z,k)-q*s(y-L,k)
    za=mid(z).l-unit('.65');zb=mid(z).l+unit('.65')
    la=mid(L).l-unit('.63');assert zb<la
    boxes=[(B(-20*Q,za),0,neg,'left'),(B(za,zb),2,neg,'interior concavity'),(B(zb,la),0,neg,'gutter')]
    for y,k,sign,kind in boxes:certify(y,lambda t:R(t,k),sign,kind)
    # Common sufficient sign for every point of the last interval, never
    # mix local derivative and curvature tests without a propagation rule.
    yi=B(la,L.h)
    if L.h<unit('7.65'):
        certify(yi,lambda t:R(t,1),pos,'cap increasing')
    else:
        certify(yi,lambda t:R(t,2),neg,'cap concavity')
    if after:
        # second-contact zero slope and concavity carry right of frozen cap
        certify(B(L.l,unit('8.50')),lambda t:R(t,2),neg,'after: concavity')
        certify(box('8.50','10.00'),lambda t:R(t,0),neg,'after: strict')
        certify(box('10.00','10.34'),lambda t:R(t,1),pos,'after: increasing')
        for y,sgn in [('10.3240686620',neg),('10.3240686626',pos)]:
            v=R(pt(y),0);assert sgn(v),(y,v)
def main():
    global FINE
    # Rational 4.672 lies strictly inside the certified post-onset interval.
    prev=None; nq=0; ns=0; trans=unit('7.80')
    for L in sub(box('4.672','7.88'),802): # each slab has width .004
        wide,z,p,q,qp,T,Tp=full(L)
        if prev is None:assert contained(box('2.327','2.332'),wide)
        else:assert contained(prev,wide),(prev,wide)
        prev=z;assert p.l>unit('.68')
        if not pos(q): assert pos(qp) and L.h<=unit('4.8');nq+=1
        if L.h<=trans:assert pos(T),(L,T)
        else:assert neg(Tp),(L,T,Tp)
        if L.l<=unit('7.876'):polar(L,z,p,q);ns+=1
    FINE=True
    # Straddle exact depinning, localize the frozen weights for post-event.
    for y,sgn in [('7.8749021311933',pos),('7.8749021311939',neg)]:
        T=full(pt(y))[5];assert sgn(T),(y,T)
    L=box('7.8749021311933','7.8749021311939');wide,z,p,q,qp,T,Tp=full(L)
    assert neg(Tp) and pos(q)
    polar(L,z,p,q,True)
    C=box('10.3240686620','10.3240686626');rho=h(C,1)-p*s(C-z,1)-q*s(C-L,1)
    cols=[(z,0,pt(1)),(L,0,pt(1)),(z,1,p),(L,1,q),(C,0,pt(1))]
    H=[[w*v*(-1)**m*s(y-t,k+m) for t,m,v in cols] for y,k,w in cols]
    for j in (2,3):
        y,k,w=cols[j];r2=h(y,2)-p*s(y-z,2)-q*s(y-L,2)
        assert neg(r2);H[j][j]=H[j][j]-w*r2
    for j in range(4):
        assert pos(H[j][j])
        for k in range(j+1,5):
            for m in range(j+1,5):H[k][m]=H[k][m]-H[k][j]*H[j][m]/H[j][j]
    He=H[4][4];assert pos(He) and pos(rho)
    print('Third-tone opening: endpoint slope',rho,'Schur pivot',He,'quadratic gain',rho*rho/He)
    print('Slabs: 802; polarized slabs:',ns,'; initial positive-weight continuation slabs:',nq)
    print('Depinning frequency:',L,'interior frequency:',z,'masses:',p,q)
    print('Slope derivative at depinning:',Tp,'left second derivative of squared loss:',-2*q*Tp)
    print('Next activation frequency lies strictly between 10.3240686620 and 10.3240686626.')
    # The following ordinary-float diagnostics independently illustrate the
    # analytic bound on cardinal sums; none is used to prove it.
    from math import pi
    nk=0
    for start in [1,2,7,23]:
        for n in [1,2,5,16,101]:
            for j in range(-25,175):
                t=(j/8+.037)*pi
                assert abs(sum(sin(k*pi-t)/(k*pi-t) for k in range(start,start+n)))<2
                nk+=1
    print('Independent favorable-side cardinal-sum diagnostic cases:',nk)
    print('Interval checks:',sorted(counts.items()))
if __name__=='__main__':main()

def independent_replay():
    # Entirely independent of sinc/h kernels, eliminated mass equations,
    # interval Newton, and Schur solution. Simpson integrates raw complex
    # profiles, first/second derivatives and least-squares normal equations.
    from cmath import exp
    from math import pi, log, sin
    n=1024
    X=[j/n for j in range(n+1)]
    W=[(1 if j in (0,n) else (4 if j%2 else 2))/(3*n) for j in range(n+1)]
    def dot(u,v):
        return sum(w*(a.conjugate()*b).real for w,a,b in zip(W,u,v))
    def solve(A,b):
        a=[row[:]+[rhs] for row,rhs in zip(A,b)]
        for j in range(len(b)):
            k=max(range(j,len(b)),key=lambda i: abs(a[i][j]))
            a[k],a[j]=a[j],a[k]; pivot=a[j][j]; assert abs(pivot)>1e-10
            a[j]=[z/pivot for z in a[j]]
            for i in range(len(b)):
                if i!=j:
                    q=a[i][j];a[i]=[x-q*y for x,y in zip(a[i],a[j])]
        return [r[-1] for r in a]
    # nd tones, all masses and the first nf frequencies free.
    def geometry(u,caps,nd,nf):
        wt=u[:nd]; loc=u[nd:]+caps
        assert len(wt)==len(loc)==nd and len(u)==nd+nf
        E=[[exp(1j*t*x) for x in X] for t in loc]
        R=[1j-sum(w*e[j] for w,e in zip(wt,E)) for j in range(n+1)]
        J=E+[[1j*x*wt[i]*e for x,e in zip(X,E[i])] for i in range(nf)]
        b=[dot(R,ci) for ci in J]
        H=[[dot(ci,cj) for cj in J] for ci in J]
        for j in range(nf):
            k=j+nd
            cross=dot(R,[1j*x*e for x,e in zip(X,E[j])])
            H[j][k]-=cross;H[k][j]-=cross
            H[k][k]-=dot(R,[-wt[j]*x*x*e for x,e in zip(X,E[j])])
        return R,J,b,H
    def optimum(u,caps,nd,nf):
        for _ in range(18):
            r,j,b,H=geometry(u,caps,nd,nf)
            if max(map(abs,b))<8e-15:return u,r,H
            du=solve(H,b)
            u=[q+t for q,t in zip(u,du)]
        raise AssertionError('raw-profile Newton did not converge')
    def moment(R,y,k):
        return dot(R,[(1j*x)**k*exp(1j*y*x) for x in X])
    def bisect(fn,a,b):
        assert fn(a)*fn(b)<0
        sign=fn(a)>0
        for _ in range(45):
            m=(a+b)/2
            if (fn(m)>0)==sign:a=m
            else:b=m
        return (a+b)/2
    seed=[.75,.235,2.45,7.875]
    frozen,R,H=optimum(seed,[],2,2)
    beta=frozen[3];assert abs(beta-7.8749021311936)<1e-8
    for v,w in zip(frozen[:3],[.755310952,.234908609,2.449166531]): assert abs(v-w)<1e-8
    gamma=bisect(lambda y:moment(R,y,0),10.32,10.33)
    assert abs(gamma-10.3240686623)<1.2e-8
    # Full Hessian response independently via solve; no Schur formula used.
    _,J,grad,B=geometry(frozen[:2]+[0]+frozen[2:],[gamma],3,2)
    rh=moment(R,gamma,1)
    vel=solve(B,[0,0,rh,0,0])
    assert abs(rh*vel[2]-.00110175985)<2e-10
    base_loss=dot(R,R)
    for t in [.002,.004,.008]:
        u=frozen[:2]+[0]+frozen[2:]
        ans,r,H=optimum(u,[gamma+t],3,2)
        assert ans[2]>0 and abs(ans[2]/t-vel[2])<.001
        assert abs((base_loss-dot(r,r))/(t*t)-rh*vel[2])<.000015
    # 17 independently fitted caps, test explicit compact residual and tail.
    counter=0
    for i in range(17):
        L=4.675+(7.87-4.675)*i/16
        sol,r,H=optimum([.73,.11,2.4],[L],2,1)
        assert min(sol[:2])>0 and moment(r,L,1)>0
        assert abs(moment(r,sol[2],0))<1e-12 and moment(r,sol[2],2)<0
        for j in range(89):
            y=-20+(L+20)*j/88
            assert moment(r,y,0)<2e-11
            counter+=1
    print('Independent raw complex-profile quadrature: 17 two-tone fits,',counter,
          'compact residual tests, both transition locations and full Hessian response matched.')
    print('Independent post-contact Newton check: three cap offsets match positive mass and quadratic gain.')
if __name__=='__main__':independent_replay()
