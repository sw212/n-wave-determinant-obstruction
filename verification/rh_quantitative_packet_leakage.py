"""Finite exact and floating checks for the stated inequalities, not a proof of RH."""
from fractions import Fraction as Q
import math as m
from bisect import bisect_left

def run():
    cover = prod = gm = mask = 0
    for R in [Q(0), Q(1,7), Q(3,2), Q(29,3), Q(101,39)]:
        for h in [Q(1,13), Q(4,3), Q(7,11)]:
            N = m.ceil(2*R/h + 2)+1
            halves = [Q(2*j+1, 2) for j in range(N)]
            val = m.prod(halves)
            assert val * 2**N >= m.factorial(N)
            prod += 1
            for d in [-R, 0, R, R/3]:
                ghosts = sorted(d+i*h*x for x in halves for i in [-1,1])
                assert ghosts[0]-h/2 <= -R-h and ghosts[-1]+h/2 >= R+h
                assert all(y-x == h for x,y in zip(ghosts,ghosts[1:]))
                for k in range(129):
                    z = -R-h+Q(k,128)*(2*R+2*h)
                    pos=bisect_left(ghosts,z)
                    assert min(abs(x-z) for x in ghosts[max(0,pos-1):pos+1])<=h/2
                    cover+=1
                for bh in [0.01,0.5,1.3,1.54]:
                    logs=2*sum(m.log(m.sin(float(x)*bh/(2*N))) for x in halves)
                    assert logs >= 2*N*m.log(bh/(2*m.pi*m.e))
                    mask+=1
    # Compare exact scaled mass (pi^2/4 suppressed) to positive 1/s^2.
    for s in range(6,601):
        gap=Q(1,s-1)-Q(1,s)
        assert gap==Q(1,s*(s-1))
        mass=s*(Q(1,(s-1)**2)-Q(1,s*s))
        assert 2<=mass*s**2<3
        gm+=1
    cf=sign=0
    for s in [6,9,16,30]:
        a=m.pi/(2*s); l=m.pi/(2*(s-1))
        for j in range(97):
            v=2*s*j/96
            length=2*s-v
            # Closed-form signed spectral autocorrelation, angular frequency v.
            closed=0.5*((l*l-a*a)*length*m.cos(a*v)+(l*l+a*a)*m.sin(a*v)/a)
            assert abs(closed)<=(l*l+a*a)*length+1e-13
            n=600
            us=(-s+(k+.5)*length/n for k in range(n))
            mid=length/n*sum(l*l*m.cos(a*(u+v))*m.cos(a*u)-a*a*m.sin(a*(u+v))*m.sin(a*u) for u in us)
            assert abs(mid-closed)<1e-5/s
            cf+=1
        for x in [j*l/30 for j in range(-100,101)]:
            G=s if abs(abs(x)-a)<1e-12 else 2*a*m.cos(s*x)/(a*a-x*x)
            assert (l*l-x*x)*G**2<=1e-12 or abs(x)<l
            sign+=1
    # Energy envelope in a model containing just the target and the two grids.
    tc=0
    for br in [8, 12, 31, 70, 120]:
        k=m.floor(br/4)
        for beta in [.1,1,2.5]:
            p=2*k
            # Incremental first 160 actual samples with absolute quadrature error absent.
            val=0.
            for j in range(160):
                x=(br+j*beta)/(2*k)
                val+=abs(m.sin(x)/x)**p
                bound=(2*k/br)**p*(1+br/(beta*(p-1)))
                assert val<=bound*(1+2e-14)
                tc+=1
    # Exact shell assignment and prime-power mass; test a coarse Chebyshev envelope.
    shells=0
    for s in [3,4,5,6]:
        end=int(m.exp(2*s))
        sieve=bytearray([1])*(end+1); sieve[0:2]=bytes([0,0])
        for p in range(2,m.isqrt(end)+1):
            if sieve[p]:
                sieve[p*p:end+1:p]=bytes((end-p*p)//p+1)
        w=0.; grouped={}
        for p in range(2,end+1):
            if not sieve[p]: continue
            n=p
            while n<=end:
                diff=2*s-m.log(n)
                assert diff>=0
                j=int(diff); term=m.log(p)*diff/m.sqrt(n)
                w+=term; grouped[j]=grouped.get(j,0)+term; n*=p
        assert abs(sum(grouped.values())-w)<1e-10*max(1,w)
        assert w<=10*m.exp(s)
        for j,total in grouped.items():
            assert total<=4*(j+1)*m.exp(s+(1-j)/2)
            shells+=1
    print(f'PASS rational finite net probes: {cover}; factorial products: {prod}; log-mask bounds: {mask}')
    print(f'PASS exact signed-mass and endpoint-margin identities: {gm}')
    print(f'PASS analytic autocorrelation vs numerical quadrature: {cf}; sign probes: {sign}')
    print(f'PASS finite prime-power shells: {shells}; synthetic tail probes: {tc}')
    print('No finite computation tests RH, infinite tail coverage or asymptotic optimality.')
if __name__=='__main__': run()
