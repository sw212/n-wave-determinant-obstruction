from cmath import exp
from math import pi,sin,sqrt,log,log2,ceil
from fractions import Fraction as F
def sinc(x): return sin(x)/x if x else 1
def rs(k):
 P=Q=[1]
 for j in range(k):P,Q=P+Q,P+[-x for x in Q]
 return P
def intval(l,r,m):
 if not m:return r-l
 return exp(-1j*pi*m*(l+r))*(r-l)*sinc(pi*m*(r-l))
counts=[0]*4
for j0 in range(4,13):
 d=F(1,2**j0); df=float(d); q=2**ceil(log2(1/(df*log(2.718281828/df))));N=q//2;assert q*d<=1 and d/2+(q+2)*d/(16*q)<d
 P=rs(N.bit_length()-1)
 mids=[F(2*j+1,2*q) for j in range(N)]
 for j,x in enumerate(mids):
  l=x-F(1,2*q);r=x+F(1,2*q)
  counts[0]+=1;assert (r<=d/4 or l>=d/4 or j==0) and not (l<d/4 and j>0)
 for m in list(range(2*q+1))+[int(2**j/df*.93) for j in range(0,13)]:
  Z=sum(s*(exp(-2j*pi*m*float(x))-exp(2j*pi*m*float(x))) for x,s in zip(mids,P))
  base=Z*sinc(pi*m/q)/q
  if m<=q:
   direct=sum(s*(intval(j/q,(j+1)/q,m)-intval(-(j+1)/q,-j/q,m)) for j,s in enumerate(P))
   assert abs(base-direct)<1e-7
   counts[1]+=1
  B=P[0]*(intval(0,df/4,m)-intval(-df/4,0,m))
  S=(base-B)*sinc(pi*m*df/(16*q))
  assert abs(S.real)<1e-8 and abs(B)<=min(df,2/(pi*m) if m else df)+1e-12
  j=max(0,ceil(log2(m*df))) if m else 0;w=df/(4*2**j)
  coeff=(1/(df*sqrt(q)) if j==0 else sqrt(q)*min(1,q*2**(-j)))*256*w*sinc(pi*m*w)**2
  assert coeff>=abs(S)-1e-11;counts[2]+=1
 for j in range(q):
  x=(j+.5)/q
  assert min(x,1-x)>df/4
  counts[3]+=1
print("Half-cell slit incidences, direct cell Fourier integrals, repaired block bounds, retained midpoint tests:",*counts)
# Test the spectral mass and the post-slit per-alias-period leakage directly.
bands=alias=0
for q in (32,64,128,256,512):
 N=q//2;P=rs(N.bit_length()-1)
 R=[sum(sign*(exp(-2j*pi*r*(j+.5)/q)-exp(2j*pi*r*(j+.5)/q)) for j,sign in enumerate(P)) for r in range(q)]
 assert abs(sum(abs(z)**2 for z in R)/q**2-1)<1e-9
 band=[r for r in range(q) if q/64<=r<=63*q/64]
 assert sum(abs(R[r])**2 for r in band)>q*q/2
 d=1/(q*log(q));eta=d/(16*q)
 for j in (1,2,7,23,int(1/d)):
  vals=[]; losses=[]
  for r in band:
   m=j*q+r
   B=P[0]*(intval(0,d/4,m)-intval(-d/4,0,m))
   base=R[r]*(-1)**j*sinc(pi*m/q)/q
   vals.append(abs((base-B)*sinc(pi*m*eta)))
   losses.append(abs(B*sinc(pi*m*eta)))
  assert sum(vals)>.045*sqrt(q)/(j+1) and sum(losses)<1/j;alias+=1
 bands+=len(band)
print("Midband Fourier masses and post-slit alias-period lower tests:",bands,alias)
# Independent signed-cell audit. Integrate directly on positive and negative
# cell fragments after cutting, rather than subtracting the independently
# integrated slit Fourier transform. Sample non-dyadic d, unbalanced q and
# both frequency signs. Check each signed repair and exact plateau lengths.
from math import floor, cosh,sinh
ind=neg=geoms=fill=0
for q in (4,8,16,32,64):
 p=rs((q//2).bit_length()-1)
 for d in (F(1,3*q),F(5,7*q),F(1,q)):
  eta=d/(16*q); df=float(d); et=float(eta)
  good=0
  for k in range(q//2):
   left=max(F(k,q),d/4)+eta/2
   right=F(k+1,q)-eta/2
   # Each j and its reflected partner contribute one positive good interval.
   assert right>left and left-eta/2>=d/4
   good+=right-left;geoms+=1
  assert 2*good>1-d
  ref={}
  for m in list(range(-q-2,q+3))+[-3*q+1,4*q+3,floor(1/et)]:
   labels=sum(s*(exp(-2j*pi*m*(k+.5)/q)-exp(2j*pi*m*(k+.5)/q)) for k,s in enumerate(p))
   base=labels*sinc(pi*m/q)/q
   cut=p[0]*(intval(0,df/4,m)-intval(-df/4,0,m))
   direct=sum(s*(intval(max(k/q,df/4),(k+1)/q,m)-intval(-(k+1)/q,-max(k/q,df/4),m)) for k,s in enumerate(p))
   assert abs(direct-(base-cut))<2e-12
   s=direct*sinc(pi*m*et);ref[m]=s
   j=max(0,ceil(log2(abs(m)*df))) if m else 0;w=df/(4*2**j)
   W=256*w*sinc(pi*m*w)**2*(sqrt(q)*min(1,q/2**j) if j else 1/(df*sqrt(q)))
   assert abs(s.real)<2e-12
   for sign in (-1,1):
    assert (sign*1j*s).real+W>=-2e-12;neg+=1
   ind+=1
  for m in range(q+1):
   assert abs(ref[m]+ref[-m])<2e-12
# Exact construction is continuous range, not rounding; replay bracketed root.
for mass in (.02,.125,.5,.9):
 for excess in (.0001,.01,.17,1.4,12):
  fun=lambda r:mass*(2*sinh(r/2)/r-1) if r else 0.
  lo,hi=0.,64.
  for _ in range(75):
   mid=(lo+hi)/2
   if fun(mid)<excess:lo=mid
   else:hi=mid
  assert abs(fun((lo+hi)/2)-excess)<1e-11;fill+=1
print("Independent post-cut integrals, both signed repairs, exact plateau-cell lengths, budget fills:",ind,neg,geoms,fill)
