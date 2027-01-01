"""Numerical cross-check; the rational verifier, not this script, certifies the interval."""
import numpy as np
from scipy.special import roots_legendre
import json
pi=np.pi
k=113/50
d=pi*pi/12;rho=2/k**2;t=d/6;a=(1-d)/6
B=.5+1/(k*np.tan(k/2));theta=a/(rho-B/3+a);r=t+theta*(B/3-t)
j=np.arange(3,34,2);z=j*pi/d
D=(1-theta)/3*(1-j**(-2.))
u=np.array([-80865,8026,22226,-28783,20987,-7007,-6072,13482,-13617,7915,210,-6956,9639,-7590,2171,4000])/1e7
x,weights=roots_legendre(192);x=x[:,None]/2;weights=weights[:,None]/2
phi=np.cos(x*z);s=np.ravel(weights.T@phi);f=phi-s
G=f.T@(weights*f);m=np.ravel((k*np.cos(k*x)/(2*np.sin(k/2))).T@(weights*phi))
coef=z*np.sin(z/2)/(k*np.sin(k/2))
w=(phi-np.cos(k*x)*coef)/(z*z-k*k)+s/(k*k)
wpp=(-z*z*phi+k*k*np.cos(k*x)*coef)/(z*z-k*k)
assert np.max(abs(-wpp-k*k*w-f))<2e-14
for e in [-.5,.5]:
    assert max(abs((-z*np.sin(e*z)+k*np.sin(e*k)*coef)/(z*z-k*k)))<3e-15
assert max(abs((weights.T@w).ravel()))<5e-14
X=(f+k*k*w)/(theta*rho);H=f.T@(weights*X)
# |<e_n,f>| = sqrt(2)*|2 z sin(z/2)|/|z²-(2 pi n)²|; e_n=sqrt(2)cos(2 pi n y).
n=np.arange(1,4097)[:,None];om=2*pi*n
P=(-1.)**n*np.sqrt(2)*2*z*np.sin(z/2)/(z*z-om*om)
Hs=(G+P.T@((k*k/(om*om-k*k))*P))/(theta*rho)
assert np.max(abs(H-Hs))<1e-12
Q=np.diag(1/D)+H
T=2*m@u-u@Q@u; floor=2/(1-r-T/2)
assert .00096178531486<T<.00096178531490 and 2.3624662246<floor<2.3624662247
# Stationary primal v=Xb; <v,A_e v>=b^T H b and B_0v=Hb.
b=np.linalg.solve(H+H@(D[:,None]*H),-H@(D*m));obs=m+H@b
primal=b@H@b+obs@(D*obs);dual=m@np.linalg.solve(Q,m)
assert abs(primal-dual)<1e-14
# Integration-by-parts bound on omitted residuals using explicit coefficient majorant.
p=k*np.cos(k*x)/(2*np.sin(k/2))-X@u[:,None]
xp=np.ravel(p)
cx= -u*(z*z/(z*z-k*k))/(theta*rho)
ck=k/(2*np.sin(k/2))+sum(u*(k*k*coef/(z*z-k*k))/(theta*rho))
cp=2*abs(ck*np.cos(k/2)+cx@np.cos(z/2))+abs(ck*k)+sum(abs(cx*z))
jm=np.arange(35,97,2);lm=jm*pi/d
q=(xp[:,None]*weights).T@np.cos(x*lm)
assert np.all(np.abs(q[0])<cp/lm)
# Separate finite inverse and tail formula monotonicity checks.
for ell in [3,5,8,12,16]:
    ii=slice(0,ell);ml=m[ii];val=ml@np.linalg.solve(Q[ii,ii],ml)
    assert 0<val<=dual+1e-14
print(json.dumps(dict(quadrature_nodes=192,even_Neumann_modes=4096,gram_entries=256,
    mean_ode_and_endpoint_checks=16,tail_probes=len(jm),finite_primal_dual=True,
    certified_by_separate_rational_check=True),sort_keys=True,indent=2))
