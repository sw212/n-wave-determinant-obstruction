import numpy as np
from scipy.linalg import solve
from scipy.optimize import root
from numpy.polynomial import Legendre,Polynomial
from numpy.polynomial.legendre import leggauss
nu=500; h=1/nu; shifts=(250,420,421); nc=3; dimension=nu*nc
N=np.arange(nu); D=np.empty((dimension,dimension)); P=[Legendre.basis(j,domain=[0,1]).convert(kind=Polynomial) for j in range(nc)]
D.fill(0); Q,R=leggauss(8); Q=(Q+1)/2; R=R/2
di=N[:,None]-N[None,:]
for a,v in enumerate(P):
 for b,z in enumerate(P):
  mass_v=float(a==0);mass_z=float(b==0);first_v=(v*Polynomial([0,1])).integ()(1);first_z=(z*Polynomial([0,1])).integ()(1)
  u=h**3*np.sign(di)*(di*mass_v*mass_z+first_v*mass_z-first_z*mass_v)
  selfpot=first_z-mass_z*Q+2*z.integ().integ()(Q)
  np.fill_diagonal(u,h**3*np.dot(R,v(Q)*selfpot));D[a::nc,b::nc]=u
M=np.zeros(dimension);M[::nc]=h
As=[]
for off in shifts:
 s=off/nu
 A=np.diag(np.tile([h*(1+s)/(2*j+1) for j in range(nc)],nu))
 shift=off*nc;idx=np.arange(dimension-shift); v=-s*s/(1-s)*h/(2*(idx%nc)+1);A[idx,idx+shift]=v;A[idx+shift,idx]=v
 As.append(A)
def calc(x,show=False):
 m,w1,w2=x;wz=[1-w1-w2,w1,w2]
 A=D+m*sum(w*a for w,a in zip(wz,As));K=np.zeros((dimension+1,dimension+1));K[:-1,:-1]=A;K[-1,:-1]=M;K[:-1,-1]=M
 v=solve(K,np.r_[np.zeros(dimension),1],assume_a='sym')[:-1]
 C=v@D@v;B=np.array([3-v@A@v for A in As])
 if show:
  print(x, list(map(float,wz)),2/(1-m),C,B,C-m*B);return v
 return C-m*B
opt=root(calc,[.1573004,.005,.1],tol=1e-12)
v=calc(opt.x,True);print(opt.success)
v=v.reshape(nu,nc)
cs=np.array([np.rint(sum((v[i,j]*P[j] for j in range(nc)),Polynomial([0])).coef*1e12).astype('int64') for i in range(nu)])
if __name__=='__main__':
 import sys
 if '--dump' in sys.argv:np.savetxt('s29polys.txt',cs,fmt='%i')
