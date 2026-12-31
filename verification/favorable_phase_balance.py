"""Finite diagnostics, not numerical solutions of the infinite cone projection."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from math import pi
x,w=leggauss(180); x=(1+x)/2; w=w/2
rng=np.random.default_rng(9217)
def kp(s):
    if abs(s)<1e-3:return -s/3+s**3/30-s**5/840
    return np.cos(s)/s-np.sin(s)/s**2
def hp(s):
    if abs(s)<1e-3:return .5-s*s/8+s**4/144
    return np.sin(s)/s-2*(np.sin(s/2)/s)**2
def inner(a,b):return np.real(np.sum(w*a*np.conj(b)))
worst=0
for j in range(250):
    s=np.sort(rng.uniform(-8,70,15)); mass=rng.uniform(0,2,15); cut=rng.integers(1,15)
    modes=np.exp(1j*s[:,None]*x); profiles=mass[:,None]*modes
    gh=profiles[cut:].sum(axis=0); gl=profiles[:cut].sum(axis=0)
    lhs=sum(m*hp(u) for u,m in zip(s[cut:],mass[cut:]))
    rhs=sum(mass[a]*mass[b]*kp(s[b]-s[a]) for a in range(cut) for b in range(cut,15))
    for err in (inner(1j,1j*x*gh)-lhs,inner(gl,1j*x*gh)-rhs,inner(gh,1j*x*gh),inner(1j-gl-gh,1j*x*gh)-(lhs-rhs)):
        worst=max(worst,abs(err))
assert worst<1e-10
print('250 synthetic finite spectra; 1000 domain/kernel checks; max error < 1e-10.')
# A half harmonic lattice can obey equality of VALUES at every site yet fail slopes.
# Finite truncation at 4n; m_j=2/s_j, s_j=(2j+1)pi so h(s_j)=m_j,
# k(s_i-s_j)=0 (i != j), kprime=1/(s_i-s_j). Observe normalized cross forces.
for n in [8,32,128,512]:
    s=pi*(2*np.arange(4*n)+1); m=2/s; d=s[None,n:]-s[:n,None]
    b=np.sum(m[n:]/s[n:]); cross=np.sum((m[:n,None]*m[None,n:])/d)
    assert abs(np.sum(m[n:]*np.array([hp(t) for t in s[n:]]))/b)<=1+2/s[n]
    assert cross/b>=np.sum(m[:n//2])*(1-1e-12)
    print(f'{n} low sites: synthetic cross force/tail reciprocal mass = {cross/b:.6f}.')
from math import pi
import numpy as np
from numpy.polynomial.legendre import leggauss
r=np.random.default_rng(61231)
x,w=leggauss(220); x=(1+x)/2; w=w/2
for j in range(160):
    A=r.uniform(-15,15); lam=r.uniform(.07,.995)
    s=A+r.uniform(0,90,20); m=r.exponential(.4,20); g=lambda y: m@np.exp(1j*s[:,None]*y)
    comp=m@np.exp(1j*(A+lam*(s-A))[:,None]*x); gy=g(lam*x); mod=np.exp(1j*(1-lam)*A*x)*gy
    assert np.max(abs(comp-mod)) < 5e-13
    a=lam*(w@abs(1j-comp)**2); b=lam*(w@abs(1j-gy)**2)
    assert a-b<=2*abs(A)*(1-lam)*lam*(w@abs(gy))+1e-12
print('320 exact-tone compression and quadratic perturbation comparisons.')
for j in range(90):
    s=np.sort(r.uniform(.1,500,300)); mass=r.uniform(0,2,300); theta=r.uniform(-pi,pi,50); a=r.uniform(0,pi/2)
    M=np.sum(mass*np.exp(1j*s))/sum(mass); c=np.cos(a)
    for th in theta:
        out=mass[np.cos(s-th)<c].sum()/sum(mass)
        assert out*(1+c)>=c-abs(M)-1e-13
print('4500 weighted circular-arc lower bounds, including variable centers and widths.')
# Feasible finite-grid positive profile: compare a physical left-endpoint localized test
# to mass-weighted, modulated and dilated atoms directly (no optimization interpretation).
for R in [20,60,120]:
    y=x-1; ph=x**3*(1-x)**3; s=np.sort(r.uniform(0,300,50)); m=r.uniform(0,1,50)
    freq=np.sum(m*np.exp(1j*s)*(np.exp(1j*(s[:,None]/R)*y)@(w*ph)))
    time=(w*ph)@(m@np.exp(1j*s[:,None]*(1+y/R)))
    assert abs(freq-time)<1e-12
print('Three direct localized endpoint Fourier-transform pairings.')
# Independent finite-difference calibration, including signed near-collisions.
from math import sin, cos
for u in np.linspace(-22,22,441):
    q=2e-5
    num=(np.sinc((u+q)/np.pi)-np.sinc((u-q)/np.pi))/(2*q)
    assert abs(kp(u)-num)<3e-10
    num=(hp(u) if abs(u)<1e-8 else ((2*sin((u+q)/2)**2/(u+q))-(2*sin((u-q)/2)**2/(u-q)))/(2*q))
    assert abs(hp(u)-num)<3e-10
print('882 signed derivative diagnostics (including zero and near resonance).')
for j in range(400):
    dy=np.cumsum(r.exponential(size=25))
    p=dy/2.**np.arange(25)
    for n in range(25):
        if p[n]>=max(p[n:]): assert all(dy[n:]<=dy[n]*2.**np.arange(25-n)*(1+1e-15))
print('400 finite dyadic suffix-maximum tests.')
