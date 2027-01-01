from fractions import Fraction as Q
from math import factorial
q=Q
def trig(x,start):
    T=lambda n: (-1)**n*x**(start+2*n)/factorial(start+2*n)
    u=sum(T(n) for n in range(20))
    return u,u+T(20)
def at(x):
    T=lambda n: (-1)**n*x**(2*n+1)/(2*n+1)
    u=sum(T(n) for n in range(30))
    return u,u+T(30)
def check():
    a5,b5=at(q(1,5)); a239,b239=at(q(1,239))
    pi,P=16*a5-4*b239,16*b5-4*a239
    tl,tu=pi*pi/72,P*P/72
    dl,du=6*tl,6*tu
    L,U=1-du,1-dl
    a,A=L/6,U/6
    k=q(113,50); rho=2/k**2
    s,S=trig(k/2,1); co,Co=trig(k/2,0); _,Sk=trig(k,1)
    B=q(1,2)+co/(k*S); Bu=q(1,2)+Co/(k*s)
    denom=rho-B/3
    denomlo=rho-Bu/3
    assert denomlo>0
    th=a/(denom+a); TH=A/(denomlo+A)
    g=rho-2/pi**2
    r=tl+th*(B/3-tl); R=tu+TH*(Bu/3-tu)
    Acap=k**2*(1+Sk/k)/(8*s**2)
    assert th>0 and TH<q(17,100) and th*g>q(3,100)
    assert k*co/(2*S)>q(1,2) and Acap<q(105,100)
    assert L>q(177,1000) and U<q(178,1000)
    root2=q(41,20); root6=q(61,25)
    assert root2**2>4*Acap and root6**2<6
    near=L**3/12-U**2*(root2+q(1,64))/(64*root6)
    assert near>q(4,100000)
    assert 2*(1-TH)*near>q(3,100*4096)
    z=q(3,100*8192)
    assert 0<r<R<1-z and du<1-R-z
    p=2/(1-r-z); P=2/(1-R-z)
    assert q('2.36113520422452')<p<P<q('2.36113520422455')
    return {'slope_floor_interval':['2.36113520422452','2.36113520422455'],
      'bare':float(2/(1-r)),'surplus_floor':float(p),
      'near_spread_lower':float(near),'theta_gamma_lower':float(th*g),
      'endpoint_profile_lower':float(k*co/(2*S))}
if __name__=='__main__': print(check())
