"""Diagnostic only; interval checker is check.py. Requires NumPy and SciPy."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
k=113/50; t=np.pi**2/72; d=6*t; rho=2/k**2; a=(1-d)/6
B=.5+1/(k*np.tan(k/2)); theta=a/(rho-B/3+a); ns=np.arange(3,34,2)
lam=ns*np.pi/d; al=(1-theta)*(1-ns.astype(float)**-2)/3
mean=np.sinc(lam/(2*np.pi)); b=lambda x:k*np.cos(k*x)/(2*np.sin(k/2))
base=np.array([-80865,8026,22226,-28783,20987,-7007,-6072,13482,-13617,7915,210,-6956,9639,-7590,2171,4000])/1e7
nodes,weights=leggauss(192)
def quad(f,l,h):
    return np.dot(weights,f((l+h)/2+(h-l)*nodes/2))*(h-l)/2
def run(u):
    def g(x):
        return np.dot(np.cos(np.outer(np.atleast_1d(x),lam))-mean,u)
    # Construct the even inverse of the Neumann operator by solving an IVP
    # with zero initial data and correcting the right boundary derivative.
    def rhs(x,Y):return Y[1],-k*k*Y[0]-g(x)[0]
    sol=solve_ivp(rhs,[0,.5],[0.,0.],method='DOP853',rtol=2e-13,atol=2e-15,dense_output=True)
    coef=sol.y[1,-1]/(k*np.sin(k/2))
    def p(x):
        return b(x)-(g(x)+k*k*(sol.sol(np.abs(x))[0,:]+coef*np.cos(k*x)))/(theta*rho)
    assert abs(quad(p,-.5,.5)-1)<5e-13
    def fold(x):
        y=np.zeros_like(x)
        for n in [-1,0]:
            z=x+n*d;sel=np.abs(z)<.5
            if np.any(sel):y[sel]+=(-1)**n*p(z[sel])
        return y
    edges=[0,d-.5,.5,d]
    energy=sum(quad(lambda x: fold(x)**2,l,h) for l,h in zip(edges,edges[1:]))
    E=quad(lambda x:p(x)**2,-.5,.5); O=quad(lambda x:p(x)*p(x+d),-.5,.5-d)
    assert abs(energy-(E-2*O))<2e-13
    j=np.r_[1,ns]; z=np.array([quad(lambda x:p(x)*np.cos(n*np.pi*x/d),-.5,.5) for n in j])
    zfold=np.array([sum(quad(lambda x:fold(x)*np.cos(n*np.pi*x/d),l,h) for l,h in zip(edges,edges[1:])) for n in j])
    assert np.max(abs(z-zfold))<2e-13
    R=d*energy/2-z[0]**2+sum((u/al)**2-2*u/al*z[1:])
    # Direct DFT of the complex phase-shifted folded grid at all odd frequencies.
    n=2**16; xx=(np.arange(n)+.5)*d/n; ff=fold(xx)
    spec=np.fft.fft(ff*np.exp(-1j*np.pi*xx/d))*d/n
    pos=spec[:n//2]*np.exp(-1j*np.pi*np.arange(n//2)/n)
    res=pos[1:].copy();res[:len(u)]-=u/al
    assert abs(np.linalg.norm(res)**2-R)<5e-5
    return R
RR=[run(u) for u in [base,np.zeros_like(base),base[::-1].copy(),base*0.5]]
assert abs(RR[0]-.000892979159125)<1e-13
print("Four independent Neumann shooting solves; four split-fold quadratures and 68 cosine moment comparisons passed.")
print("Four independent 65,536-point complex DFT residual energies agree within 5e-5.")
print("S20 witness full squared residual is %.11f to numerical precision." % RR[0])
