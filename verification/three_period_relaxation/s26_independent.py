"""Physical-space Legendre replay of the S25 minimax. Numerical, not interval evidence.
The matrices are built from the two original integrals, not the reflected Euler equations.
"""
import numpy as np
from numpy.polynomial import Legendre
from numpy.polynomial.legendre import leggauss
from scipy.linalg import solve, null_space, eigvalsh
from scipy.optimize import brentq
t=np.pi**2/72; d=6*t; a=(1-d)/6; L=.5; h=d-L
edges=[0.,h,d/2,L]
def run(deg,order):
 u,y=leggauss(order); xx=np.r_[tuple(((e+j)+(e-j)*u)/2 for j,e in zip(edges,edges[1:]))]; w=np.r_[tuple((e-j)*y/2 for j,e in zip(edges,edges[1:]))]
 def evalpoly(x):
  X=[];J=[]
  for j,e in zip(edges,edges[1:]):
   for n in range(deg):
    P=Legendre.basis(n,domain=[j,e]);X.append(np.where((x>=j)&(x<e),P(x),0.));J.append(P.integ(lbnd=j)(np.clip(x,j,e)))
  return np.array(X).T,np.array(J).T
 X,J=evalpoly(xx);m=evalpoly(np.array([L]))[1][0];M=2*X.T@(w[:,None]*X);C=-4*J.T@(w[:,None]*J);B=null_space(m[None,:]);U=xx>h
 R=X[U].T@(w[U,None]*evalpoly(d-xx[U])[0]);R=(R.T+R)/2
 A=a*M-2*t*R
 def trial(beta,mu):
  H=C+beta*A+mu*M
  K=np.block([[H,2*m[:,None]],[2*m[None,:],np.zeros((1,1))]])
  q=solve(K,np.r_[np.zeros(len(m)),1.],assume_a='sym')[:-1]
  assert abs(2*m@q-1)<1e-12
  return .5-3*mu+q@H@q, q
 def root(beta):
  mu=brentq(lambda mu: trial(beta,mu)[0],.154,.1545,xtol=1e-15)
  return mu,trial(beta,mu)[1]
 def derivative_numerator(beta):
  mu,q=root(beta);return q@A@q
 beta=brentq(derivative_numerator,.919,.928,xtol=1e-13)
 mu,q=root(beta);norm=q@M@q; dist=.5+q@C@q
 assert abs(dist/(3-norm)-mu)<3e-13 and abs(q@A@q)<4e-13
 # Hessians w.r.t. signed mass-zero perturbations. For odd f, the primitive
 # from -L on the positive half is J(x)-J(L), and the reflected correlation flips sign.
 O=J-m[None,:];Hodd=-4*O.T@(w[:,None]*O)+beta*(a*M+2*t*R)+mu*M
 Heven=B.T@(C+beta*A+mu*M)@B
 ev=np.min(eigvalsh(Heven,B.T@M@B));od=np.min(eigvalsh(Hodd,M))
 assert min(ev,od)>0 and norm+dist<3
 # Independent physical half-swap quadrature: split exactly at reflected cell endpoints.
 e=(1-d)/2
 G=0.
 for low,high in [(0,e),(e,2*e),(2*e,.25)]:
  z=(low+high+(high-low)*u)/2
  diff=(evalpoly(z)[0]-evalpoly(.5-z)[0])@q
  G+=(high-low)/2*sum(y*diff**2)
 return G
for n in [4,6,9,12]:
 g=run(n,32)
 print('degree count',n,'half-swap norm squared',format(g,'.10f'))
 assert .04833830<g<.05203923
