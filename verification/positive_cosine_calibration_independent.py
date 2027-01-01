"""Independent exact tests for shared-charge algebra; separate continuum calibration replay."""
from itertools import product
from fractions import Fraction as Q
import mpmath as mp
import json

def stats(masses,d):
    n=len(masses); n0=Q(1,n); A=n*sum(x*x for x in masses)
    # Integrate 2F(1-F) on each independent segment of the cumulative.
    lo=Q(0); C=Q(0); edges=[i*n0 for i in range(n+1)]
    for m in masses:
        C += 2*n0*(lo+m/2-lo*lo-lo*m-m*m/3)
        lo+=m
    R=Q(0); S=Q(0)
    # Intersection length for R; inclusion-exclusion of cubic primitives for the two wings of K.
    def f(z): return max(Q(0),z-d)**3/6
    for i,mi in enumerate(masses):
        for j,mj in enumerate(masses):
            a,b=edges[i:i+2]; u,v=edges[j:j+2]
            R+=n*n*mi*mj*max(Q(0),min(b,v-d)-max(a,u-d))
            S+=2*n*n*mi*mj*(f(v-a)-f(v-b)-f(u-a)+f(u-b))
    return A,C,R,S

def rational():
    # A rational nearby period makes all polynomial and lattice operations exact.
    # This tests the elimination, not a substitution for the actual pi-dependent identity.
    d=Q(822467,1000000); t=d/6; a=(1-d)/6; v=1/d-1
    all_profiles=disconnected=cases=large=gaplarge=0
    for n in (3,4,5):
        for j,w in enumerate(product(range(3),repeat=n)):
            if not sum(w) or (j%4 and len(set(w))!=1): continue
            b=[Q(x,sum(w)) for x in w]; A,C,R,S=stats(b,d)
            F=3-A
            if F<=C: continue
            all_profiles+=1
            disconnected+=int(any(x==0 and any(b[:i]) and any(b[i+1:]) for i,x in enumerate(b)))
            assert S>=0
            E=C-t*F; e=E/F; D=E-2*t*R; U=1-C/F; p=(3-d*(A+2*R))/F
            assert p-1==((1-d)*A+6*D)/F-6*e
            assert 3*t+(a-t)*A+D==C+a*A-2*t*R
            for z in [Q(0),Q(1,1000),Q(1,100),Q(1,20),U/5,U/2]:
                if not 0<=z<U: continue
                # a' is chosen from the unnormalized lattice caps, not recovered from c.
                J=d*(A+2*R)
                for slack in [Q(0),Q(1,10000),Q(1,100)]:
                    intercept=min(A-1+F*z,J-1+F*z/d,2-Q(1,10000))-slack
                    c=(F-C-F*z)/(2-intercept)
                    assert 0<c<1 and c<=U-(1-c)*z and c*p<=U+(c/d-1)*z
                    cases+=1
                    if c>d:
                        large+=1; gaplarge+=int(z>0)
                        assert (1-c)*(p-1)<=v*(U-c)
                        assert F*(1-c)>=max(C,3*t+(a-t)*A+D)
    assert large>20 and gaplarge>10 and disconnected>5
    return dict(profiles=all_profiles,disconnected=disconnected,relaxed_lattice_inputs=cases,c_above_d=large,c_above_d_nonzero_charge=gaplarge)

def continuous():
    mp.mp.dps=60
    k=mp.mpf(113)/50; rho=2/k**2; t=mp.pi**2/72; d=6*t; a=(1-d)/6
    s=mp.sin(k/2); b=lambda x:k*mp.cos(k*(x-mp.mpf('.5')))/(2*s)
    B=mp.mpf('.5')+mp.cot(k/2)/k; A=mp.quad(lambda x:b(x)**2,[0,1])
    gamma=rho-2/mp.pi**2; theta=a/(rho-B/3+a); r=t+theta*(B/3-t)
    F=lambda x:mp.mpf('.5')+mp.sin(k*(x-mp.mpf('.5')))/(2*s)
    C=2*mp.quad(lambda x:F(x)*(1-F(x)),[0,1]); assert abs(C+rho*A-B)<mp.mpf('1e-50')
    for j in range(13):
        x=mp.mpf(j)/12
        val=rho*b(x)+mp.quad(lambda y:abs(x-y)*b(y),[0,x,1])
        assert abs(val-B)<mp.mpf('1e-50')
    N=0
    for j in range(1,8):
        for l in range(1,4):
            for sign in (-1,1):
                u=mp.mpf(l)*sign/32; h=lambda x:u*mp.cos(j*mp.pi*x)
                H=lambda x:u*mp.sin(j*mp.pi*x)/(j*mp.pi)
                Ap=mp.quad(lambda x:(b(x)+h(x))**2,[0,1])
                Cp=2*mp.quad(lambda x:(F(x)+H(x))*(1-F(x)-H(x)),[0,1])
                res=Cp+rho*Ap-B
                assert abs(res-(rho-2/(j*mp.pi)**2)*u**2/2)<mp.mpf('1e-48')
                assert res>=gamma*u**2/2-mp.mpf('1e-48')
                N+=1
    out=2/(1-r-mp.mpf(3)/819200)
    assert mp.mpf('2.36113520422452')<out<mp.mpf('2.36113520422455')
    return dict(potential_sites=13,energy_perturbations=N,floor=mp.nstr(out,22))
if __name__=='__main__': print(json.dumps({**rational(),**continuous()},indent=2,sort_keys=True))
