from numpy.polynomial import Legendre,Polynomial
from numpy.polynomial.legendre import leggauss
import numpy as np
from scipy.linalg import solve
from scipy.optimize import root
import sys
h=.5;s=.92;b=s-h;e=1-s
edges=np.array([0,e,b,h,h+e,s,1]);dx=np.diff(edges)
nc=8;N=6*nc; basis=[Legendre.basis(j,domain=[0,1]).convert(kind=Polynomial) for j in range(nc)]
U,W=leggauss(16);U=(1+U)/2;W/=2
B=np.array([v(U) for v in basis]);M=np.zeros(N);D=np.zeros((N,N));mass=np.zeros((N,N));S1=np.zeros((N,N));S2=np.zeros((N,N))
for i,(l,w) in enumerate(zip(edges,dx)):
 for a,P in enumerate(basis):
  I=i*nc+a;M[I]=w*float(a==0);mass[I,I]=w/(2*a+1)
  S1[I,((i+3)%6)*nc+a]=mass[I,I]
  if i in (0,5):S2[I,(5-i)*nc+a]=mass[I,I]
  for j,(L,v) in enumerate(zip(edges,dx)):
   for b,Q in enumerate(basis):
    J=j*nc+b
    if i==j:
      f0= float(b==0);f1=(Q*Polynomial([0,1])).integ()(1)
      D[I,J]=w**3*(B[a]*W)@(f1-f0*U+2*Q.integ().integ()(U))
    else:
      A0=float(a==0);B0=float(b==0);A1=(P*Polynomial([0,1])).integ()(1);B1=(Q*Polynomial([0,1])).integ()(1)
      D[I,J]=w*v*np.sign(i-j)*((l-L)*A0*B0+w*A1*B0-v*A0*B1)
D=(D+D.T)/2
Ah=1.5*mass-.5*S1;Dh=h*(mass+S1);Ds=s*(mass+S2)
def f(x,out=False):
 mu,lam=x;c=1-mu;w=(1-c/s)/(c/h-c/s);H=mass-c*(w*Dh+(1-w)*Ds)
 T=(1-lam)*mu*Ah+lam*H
 K=np.zeros((N+1,N+1));K[:-1,:-1]=D+T;K[:-1,-1]=M;K[-1,:-1]=M
 v=solve(K,np.r_[np.zeros(N),1],assume_a='sym')[:-1];cc=v@D@v
 Y=[cc+mu*(v@Ah@v)-3*mu,cc+v@H@v-3*mu]
 if out:return v,Y,w,T,H
 return Y
opt=root(f,[.1577,.12],tol=1e-12);print('root',opt.success,opt.x,repr(opt.x[0]),repr(opt.x[1]),2/(1-opt.x[0]),opt.fun)
V,Y,w,T,H=f(opt.x,True)
alpha=V@mass@V-V@Dh@V;print('C n charge',V@D@V,V@mass@V,alpha)
mu,lam=opt.x;c=1-mu;G0=mu*(1-lam)*1.5+lam*(1-c*(w*h+(1-w)*s));off1=-(1-lam)*mu*.5-lam*c*w*h;off2=-lam*c*(1-w)*s
print('diag/couplings',G0,off1,off2)
for g in [.0001,.001,.005,.01,.02,.03,.04,.05,.06,.07]:
 ratio=0;ok=True
 for oo,L,R in [([0,h,s-h,s],0,1-s),([0,h],1-s,s-h)]:
  K=np.eye(len(oo))*(G0-g-1/(2*np.pi**2));K[0,1]=K[1,0]=off1
  if len(oo)==4:K[2,3]=K[3,2]=off1;K[0,3]=K[3,0]=off2
  eig=np.linalg.eigvalsh(K);ok&=eig.min()>0
  z=np.array([np.sqrt(2)*np.cos(np.pi*(o+L+(R-L)*U)) for o in oo]);ratio+=(R-L)*np.einsum('ip,ij,jp,p->',z,np.linalg.inv(K),z,W)*3/(2*np.pi**2)
 print('g & rank one',g,ok,ratio)
V=V.reshape(6,nc)
cs=np.array([np.rint(sum((V[i,j]*basis[j] for j in range(nc)),Polynomial([0])).coef*1e12).astype('int64') for i in range(6)])
print(cs.tolist())
if '--dump' in sys.argv:np.savetxt('s31polys.txt',cs,fmt='%i')
