"""Primal piecewise Legendre calculation, independently of shooting."""
import numpy as np
from numpy.polynomial import Legendre
from numpy.polynomial.legendre import leggauss
from scipy.linalg import solve
k=2.26; t=np.pi**2/72; d=6*t; h=d-.5; rho=2/k**2
B0=.5+1/np.tan(k/2)/k; aa=(1-d)/6; th=aa/(rho-B0/3+aa)
A=th*rho;b=(1-th)*t;omega=np.pi/d
edges=[0,h,d/2,.5]
def test(n,nq):
    lpts,lwt=leggauss(nq)
    pts=np.concatenate([(e+a+(e-a)*lpts)/2 for a,e in zip(edges,edges[1:])]);wt=np.concatenate([(e-a)*lwt/2 for a,e in zip(edges,edges[1:])])
    def op(x):
        val=[];J=[]
        for a,e in zip(edges,edges[1:]):
            for j in range(n):
                poly=Legendre.basis(j,domain=[a,e]);anti=poly.integ(lbnd=a)
                val.append(np.where((x>=a)&(x<e),poly(x),0.))
                J.append(anti(np.clip(x,a,e)))
        return np.array(val).T,np.array(J).T
    X,G=op(pts); _,m=op(np.array([.5]));m=m[0]
    c=pts<d/2;q=pts[c];y,w=wt[c],wt
    neg=q>h; RX,RG=op(d-q)
    Q=X[c]-RX*neg[:,None];U=G[c]+(RG-m[None,:])*neg[:,None]
    def inner(x,w,z):return x.T@(w[:,None]*z)
    B=k*np.cos(k*pts)/(2*np.sin(k/2));JB=np.sin(k*pts)/(2*np.sin(k/2))
    E=2*A*(inner(X,w,X)-k*k*inner(G,w,G))+2*b*(inner(Q,y,Q)-omega**2*inner(U,y,U))
    # Integrate the ORIGINAL positive-part kernel over both opposite-sign triangles.
    # Split the moving lower limit at every polynomial endpoint; no transmission ODE.
    R=np.zeros_like(E)
    for qi,xi in enumerate(pts):
        for aa,ee in zip(edges,edges[1:]):
            lo=max(aa,d-xi)
            if lo>=ee:continue
            u=(lo+ee+(ee-lo)*lpts)/2;du=(ee-lo)*lwt/2
            block,_=op(u)
            R+=2*w[qi]*np.outer(X[qi],(du*(u+xi-d))@block)
    assert np.max(abs(R-R.T))<1e-14
    gamma=2*(1-th);E+=gamma*(R+R.T)/2
    v=2*A*(X.T@(w*B)-k*k*G.T@(w*JB))
    K=np.block([[E,2*m[:,None]],[2*m[None,:],np.zeros((1,1))]])
    sol=solve(K,np.r_[v,1.],assume_a='sym');p=sol[:-1]
    T=2*A*np.sum(w*((X@p-B)**2-k*k*(G@p-JB)**2))+2*b*np.sum(y*((Q@p)**2-omega**2*(U@p)**2))
    T+=gamma*(p@R@p)
    assert abs(2*m@p-1)<1e-12 and max(abs(K@sol-np.r_[v,1.]))<1e-11
    return T
for nq in (24,48):
    vs=[test(n,nq) for n in (1,2,3,4,5,8,12)]
    assert np.all(np.diff(vs)<5e-14)
    assert abs(vs[-1]-.0021369805829768644)<1e-13
print("14 direct mass-constrained Galerkin solves, independently integrating both positive-part triangles. Both 36-dimensional objectives agree with the transmission value within 1e-13.")
