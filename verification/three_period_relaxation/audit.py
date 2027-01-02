"""Independent numerical integrations from the physical density and actual folded periods.
Not part of the proof of outward endpoints. Requires numpy, scipy.
"""
import numpy as np, ast
from pathlib import Path
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.polynomial import polyval,polyint
from scipy.linalg import eigvalsh
src=Path(__file__).with_name('check.py').read_text()
cs=np.array(ast.literal_eval(next(l[6:] for l in src.splitlines() if l.startswith('coefs='))))/1e12
d=np.pi**2/12;h=.5
edges=np.array([0,1-d,d-h,h,1.5-d,d,1]);width=np.diff(edges)
X,W=leggauss(12)
def quad(a,b,f):return (b-a)*W@f((a+b+(b-a)*X)/2)/2
def oncells(f,es=edges):return sum(quad(a,b,f) for a,b in zip(es,es[1:]) if b>a+1e-14)
def get(x,v):
 i=np.clip(np.searchsorted(edges,x,side='right')-1,0,5); u=(x-edges[i])/width[i]
 return sum(u**j*v[i,j] for j in range(v.shape[1]))
mass=oncells(lambda x:get(x,cs));cs/=mass
def p(x):return np.where((x>=0)&(x<=1),get(x,cs),0.)
cum=np.stack([polyint(c)*w for c,w in zip(cs,width)]);cum[:,0]=np.r_[0,np.cumsum(cum.sum(axis=1))[:-1]]
C=2*oncells(lambda x:get(x,cum)*(1-get(x,cum))); n=oncells(lambda x:p(x)**2)
def J(s):
 es=np.unique(np.clip(np.r_[0,edges%s,s],0,s))
 return s*oncells(lambda x:sum(p(x+i*s) for i in range(1+int(1/s)))**2,es)
def B(s):return 3-n-s*(n-J(s))/(1-s)
mu=max(C/B(s) for s in [h,d])
print('Physical trial C, n, J_half, J_d:',*[f'{x:.12f}' for x in [C,n,J(h),J(d)]])
print('Physical active objectives:',*[f'{2/(1-C/B(s)):.13f}' for s in [h,d]])
assert abs(2/(1-mu)-2.37293523051848)<1e-12
lo=.15716199318129;beta=.1133483188718;g=.05;a0=1/(2*np.pi**2)
# Form the inverse quadratic scalar by solving M v=phi directly, rather than cofactors.
def rnorm(off,lo_u,hi_u):
 mat=np.eye(len(off))*(lo*((1-beta)*1.5+beta*(1+d)) -a0-g)
 for i,o in enumerate(off):
  for j,b in enumerate(off):
   if np.isclose(abs(b-o),.5):mat[i,j]=-lo*(1-beta)/2
   if np.isclose(abs(b-o),d):mat[i,j]=-lo*beta*d*d/(1-d)
 assert min(eigvalsh(mat))>0
 def q(x):
  phi=np.sqrt(2)*np.cos(np.pi*(np.array(off)[:,None]+x[None,:]));return (phi*np.linalg.solve(mat,phi)).sum(axis=0)
 return quad(lo_u,hi_u,q)
rr=3*a0*(rnorm([0,h,d-h,d],0,1-d)+rnorm([0,h],1-d,d-h))
print('Physical rank-one norm:',f'{rr:.12f}');assert .7134<rr<.7713
if __name__=='__main__' and '--scan' in __import__('sys').argv:
 from scipy.optimize import minimize_scalar
 z=np.linspace(.1,.842,161);top=sorted([(C/B(s),s) for s in z],reverse=True)[:5]
 print(top);i=top[0][1];res=minimize_scalar(lambda s:-C/B(s),bounds=(i-.01,i+.01),method='bounded');print(res.x,-res.fun,2/(1+res.fun))
