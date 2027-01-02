"""Full-interval constant-cell replay. No imposed parity; exact cell integration formulas."""
import numpy as np
from scipy.linalg import solve
from scipy.optimize import root
t=np.pi**2/72; d=6*t; a=(1-d)/6;h=d-.5
for n in (16,32,64):
 br=[-.5,-h,h,.5]
 edge=np.concatenate([np.linspace(x,y,n+1)[:-1] for x,y in zip(br,br[1:])]+[[.5]])
 l=edge[:-1];r=edge[1:];m=r-l;x=.5*(l+r);M=np.diag(m)
 C=(m[:,None]*m)*abs(x[:,None]-x)
 np.fill_diagonal(C,m**3/3)
 R=np.maximum(0,np.minimum(r[:,None]+d,r)-np.maximum(l[:,None]+d,l))
 H=a*M-t*(R+R.T)
 def residual(q,extra=False):
  b,mu=q
  V=C+b*H+mu*M
  K=np.block([[V,m[:,None]],[m[None,:],np.zeros((1,1))]])
  y=solve(K,np.r_[np.zeros(len(m)),1.],assume_a='sym')[:-1]
  assert abs(y@m-1)<1e-12
  if extra:return y
  return [y@V@y-3*mu,y@H@y]
 z=root(residual,[.92678,.1542789],tol=1e-12);assert max(abs(i) for i in residual(z.x))<1e-12
 b,mu=z.x;p=residual(z.x,True);val=2/(1-mu)
 assert np.min(p)>0 and max(abs(p-p[::-1]))<1e-10
 assert abs(val-2.364845794225505)<.07/n**2 and abs(b-.92678406)<.8/n**2
 print('cells',3*n,'weight',format(b,'.8f'),'floor',format(val,'.9f'),'range',format(min(p),'.4f'),format(max(p),'.4f'))
print('Exact cell-pair integrals, unrestricted real trial vectors. Numerical consistency check only.')
