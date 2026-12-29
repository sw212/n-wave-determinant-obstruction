from fractions import Fraction as Q
def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def minus(a,b):return (a[0]-b[0],a[1]-b[1])
def times(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def timesr(a,b):return (a[0]*b,a[1]*b)
def norm2(a):return a[0]**2+a[1]**2
def divide(a,b):return timesr(times(a,(b[0],-b[1])),1/norm2(b))
def real(r):return (Q(r),Q(0))
one=real(1); count=0
for k in range(-40,41):
 t=Q(k,7)
 w=( (1-t*t)/(1+t*t),2*t/(1+t*t) )
 assert norm2(w)==1
 z=times(w,w)
 for rho in map(Q,('1/4','3/4','9/10','99/100')):
  d=minus(one,timesr(z,rho))
  v=timesr(divide(minus(one,z),d),(1+rho)/2)
  assert norm2(v)<=1
  assert minus(one,v)==timesr(divide(plus(one,z),d),(1-rho)/2)
  # p/A with A=(1-z)^2/(1+b*z)^2.
  b=Q(1,5);den=plus(one,timesr(z,b)); A=divide(times(minus(one,z),minus(one,z)),times(den,den))
  p=times(v,v)
  ratio=timesr(divide(times(den,den),times(d,d)),((1+rho)/2)**2)
  assert times(A,ratio)==p
  assert norm2(ratio)<=((1+b)**2/(1-rho)**2)**2
  # Verify the O(1-rho) estimate with a conservative explicit constant.
  assert norm2(times(A,minus(one,p)))<=(Q(8)*(1-rho)/(1-b)**2)**2
  count+=1
print("Exact rational-circle physical cutoff, ideal factorization and rates:",count)
c=Q(0)
for a in (Q(1,5),Q(1,2),Q(9,10)):
 for h in range(4):
  b=Q(1,3)
  def J(w):return w**(2*h+1)*((w*w+b)/(1+b*w*w))**2
  M=1/J(a)
  for sign in (-1,1):
   w=sign*a
   assert J(w)*M==sign
   assert J(w)*M*(1-a**4)/(1-a*a*w*w)==sign
  # Hardy norm squared strictly less than the pure H∞ minimizer's squared norm.
  assert M*M*(1-a**4)<M*M
  # At z=0 the respective reduced continuations differ.
  assert M*(1-a**4)!=M
  c+=1
print("One-pair bare Hardy and H-infinity exact distinctions:",c)

# Rational model-space fixture: inner B=P/Q degree d<n, and Q/D_L, P/D_L
# are legitimate vectors. Independently verify cancellation, boundary norm,
# and a strictly positive lower bound for |Q/D_L| on rational circle points.
def bprod(w, nodes, numerator):
    val=one
    for a in nodes:
        factor=minus(w,real(a)) if numerator else minus(one,timesr(w,a))
        val=times(val,factor)
    return val

certs=0
for spectral in [(Q(1,3),-Q(1,3),Q(0)),
                 (Q(0),Q(0),Q(1,4),Q(1,4),-Q(1,4),-Q(1,4)),
                 (Q(1,4),-Q(1,4),Q(2,3),-Q(2,3),Q(0))]:
    for roots in [(),(Q(0),),(Q(1,7),-Q(2,5))]:
        assert len(roots)<len(spectral)
        lower=Q(1)
        for a in roots: lower*=1-abs(a)
        for a in spectral: lower/=1+abs(a)
        for k in range(-10,11):
            t=Q(k,3)
            w=((1-t*t)/(1+t*t),2*t/(1+t*t))
            den=bprod(w,spectral,False)
            num=bprod(w,roots,True)
            bot=bprod(w,roots,False)
            u=divide(bot,den)
            v=divide(num,den)
            assert times(divide(num,bot),u)==v
            assert norm2(v)==norm2(u)>=lower*lower>0
            certs+=1
print("Finite rational model-space norming-vector identities and lower bounds:",certs)
print("Finite algebra only: no certificate of infinite-spectrum extremality or arithmetic density.")
