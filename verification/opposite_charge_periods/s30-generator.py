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

from scipy.optimize import brentq
wlo=[1-.0032914545559253-.1004954921208200,.0032914545559253,.1004954921208200]
lowA=sum(w*A for w,A in zip(wlo,As))
base=np.diag(np.tile([h/(2*j+1) for j in range(nc)],nu))
DJs=[]
for k in (250,460):
 s=k/nu;DJ=s*base
 i=np.arange(dimension-k*nc);v=s*h/(2*(i%nc)+1);DJ[i,i+k*nc]=v;DJ[i+k*nc,i]=v
 DJs.append(DJ)
def solve1(m,l):
 c=1-m;wh=(1-c/.92)/(c/.5-c/.92)
 H=(1-l)*m*lowA+l*(base-c*(wh*DJs[0]+(1-wh)*DJs[1]))
 K=np.zeros((dimension+1,dimension+1));K[:-1,:-1]=D+H;K[-1,:-1]=M;K[:-1,-1]=M
 v=solve(K,np.r_[np.zeros(dimension),1],assume_a='sym')[:-1]
 return v,v@((D+H)@v)-3*m
for l in [.0478]:
 mu=brentq(lambda m:solve1(m,l)[1],.1572,.1580,xtol=1e-14)
 v,y=solve1(mu,l); print('lambda/mu/cost',l,mu,2/(1-mu))
 if l==.0478:
  V=v.reshape(nu,nc); cs=np.array([np.rint(sum((V[i,j]*P[j] for j in range(nc)),Polynomial([0])).coef*1e12).astype('int64') for i in range(nu)])
  if '--dump' in __import__('sys').argv:np.savetxt('s30polys.txt',cs,fmt='%i')
