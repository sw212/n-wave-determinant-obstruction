"""S30's independent rational test. All proof assertions below use Fractions."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb
BASE=Path(__file__).resolve().parent
N=500
h,r,q,s=Q(1,2),Q(21,25),Q(421,500),Q(23,25)
mu=Q('.15744615674871'); c=1-mu
origin=Q('.157300453009052')
lam=Q('.0478')
t,v=Q('.0032914545559253'),Q('.1004954921208200')
w=[1-t-v,t,v]; per=[h,r,q]
wh=(1-c/s)/(c/h-c/s)
assert 0<wh<1 and wh*(c/h-1)+(1-wh)*(c/s-1)==0
G=(1-lam)*(Q('.04783')-7*(mu-origin))+lam*(1-Q('.203')-2*c*(wh*h+(1-wh)*s))
assert G>Q('.012') and max(1+x+x*x/(1-x) for x in per)<7
def ev(p,u):
    a=Q(0)
    for x in reversed(p):a=a*u+x
    return a
def integ(p,u):
    return u*ev([a/(i+1) for i,a in enumerate(p)],u)
def rule(d):
    x=[Q(i,d) for i in range(d+1)];ww=[]
    for j in range(len(x)):
        p=[Q(1)]
        for k in range(len(x)):
            if j==k:continue
            pp=[Q(0)]*(len(p)+1)
            for i,a in enumerate(p):pp[i]-=x[k]*a/(x[j]-x[k]);pp[i+1]+=a/(x[j]-x[k])
            p=pp
        ww.append(integ(p,1))
    assert all(sum(a*b**j for a,b in zip(ww,x))==Q(1,j+1) for j in range(d+1))
    return list(zip(x,ww))
p=[list(map(Q,l.split())) for l in (BASE/'s30polys.txt').read_text().splitlines()]
assert len(p)==N and all(len(row)==3 for row in p)
mass=sum(integ(k,1) for k in p)/N;p=[[a/mass for a in row] for row in p]
assert min(x[0]+sum(min(t,0) for t in x[1:]) for x in p)>0
A=[Q(0)];A1=[Q(0)]
for j,pp in enumerate(p):
    A.append(A[-1]+integ(pp,1)/N)
    A1.append(A1[-1]+(j*integ(pp,1)+integ([Q(0)]+pp,1))/N**2)
assert A[-1]==1
qn=rule(8)
n=C=pTp=z1=z2=Q(0);Js=[Q(0) for i in range(4)]
for j,pp in enumerate(p):
    for u,a in qn:
        a/=N;x=(j+u)/N;f=ev(pp,u)
        au=A[j]+integ(pp,u)/N;a1=A1[j]+(j*integ(pp,u)+integ([Q(0)]+pp,u))/N**2
        kf=2*x*au-2*a1+A1[-1]-x
        folds=[]
        for i,k in enumerate([250,420,421,460]):
            shift=sum(ev(p[y],u) for y in (j-k,j+k) if 0<=y<N)
            folds.append(Q(k,N)*(f+shift)); Js[i]+=a*f*folds[-1]
        low=sum(wi*((1+si)*f-si/(1-si)*(ff-si*f)) for wi,si,ff in zip(w,per,folds))
        # ff = si*(f+shift); this formula recovers the operator A_si.
        high=f-c*(wh*folds[0]+(1-wh)*folds[3])
        Tf=(1-lam)*mu*low+lam*high
        C+=2*a*au*(1-au);n+=a*f*f;pTp+=a*f*Tf
        z1+=a*(kf+Tf);z2+=a*(kf+Tf)**2
rs=z2-z1*z1;Y=C+pTp-3*mu;surplus=Y-rs/G
assert rs>=0 and Y>0 and surplus>0 and n+C<3
print('wh, continuing continuum gap',float(wh),float(G))
print('squared residual, trial and global surplus',float(rs),float(Y),float(surplus))
print('mixed-charge floor',float(2/c))
assert 2/c>Q('2.3737355375204')
print('J half,r,q,23/25',*[float(z) for z in Js])
print('kernel pair-spread, norm',float(C),float(n))

# An upper witness for all six tests, including the irrational period.
# Mid-interval autocorrelation by the two shifted unit cells; derivative-free
# near an irrational shift, via ||translation(p)-p||_1 <= TV(p)*distance.
def rawcorr(s):
    k=int(N*s);u=N*s-k;w=1-u
    lo=[[sum(p[i][a]*p[i+k][b] for i in range(N-k)) for b in range(3)] for a in range(3)]
    hi=[[sum(p[i][a]*p[i+k+1][b] for i in range(N-k-1)) for b in range(3)] for a in range(3)]
    return sum(lo[a][b]*sum(Q(comb(b,j),a+j+1)*u**(b-j)*w**(a+j+1) for j in range(b+1))+
               hi[a][b]*sum(Q(comb(a,j),b+j+1)*w**(a-j)*u**(b+j+1) for j in range(a+1)) for a in range(3) for b in range(3))/N
def atan_lohi(k):
    lo=sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(20))
    return lo,lo+Q(1,41*k**41)
a5,b5=atan_lohi(5);a239,b239=atan_lohi(239)
dl=(16*a5-4*b239)**2/12;du=(16*b5-4*a239)**2/12
d0=Q('.822467033424113');assert max(abs(dl-d0),abs(du-d0))<Q('1e-15')
sup=max(sum(abs(a) for a in pp) for pp in p)
tv=abs(p[0][0])+abs(sum(p[-1]))+sum(abs(a[0]-sum(b)) for a,b in zip(p[1:],p))+sum(sum(abs(v) for v in z[1:]) for z in p)
R0=rawcorr(d0);err=sup*tv*Q('1e-15');Jdlow=dl*(n+2*(R0-err))
alpha=n-Js[0] # intersection of unit and half budgets, actual unnormalized charge
cu=Q(2)/Q('2.376099');assert 0<alpha<3-n-C
# In the one potentially irrational test, use a lower J and the upper period
# for a rigorous lower bound on alpha/s.
checks=[(Q(1),n),(h,Js[0]),(r,Js[1]),(q,Js[2]),(s,Js[3]),(du,Jdlow)]
slacks=[3-n-C-alpha-cu*(3-j-alpha/x) for x,j in checks]
assert min(slacks)>0
print('six-test upper target, charge, minimum slack',float(2/cu),float(alpha),float(min(slacks)))
