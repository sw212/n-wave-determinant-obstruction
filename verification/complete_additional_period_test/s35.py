"""S35: corner data for the exact attainment/unique-base proof. Requires S33 audit.py."""
from audit import *
P=Trial([Q(0),1-s,s-h,h,h+1-s,s,Q(1)],rows('s31polys.txt'))
l0=Q('.14279053238086');eps=Q('1e-5');mm=Q('.1573778955404710');mt=Q('.1573778955404720')
F=[aff([Q(-1,6),Q(1),-Q(1)],a,b-a) for a,b in zip(P.E,P.E[1:])]; nn=P.dot(F,F)
assert nn==Q(1,180) and sum(dx*av(r) for dx,r in zip(P.dx,F))==0
M=2*(1-l0)+l0*(2*h*h+2*s*s)/(s-h)
assert Q('.04')-M*abs(mt-Q('.15737789554043'))-(1+2*mt)*eps>Q('.039')
assert lower(P,mm,l0,{h:Q(1)},Q('.039'))[-1]>Q('2.16e-16')
for m in [mm,mt]:
 for sig in [-1,1]:
  l=l0+sig*eps;c=1-m;w=h*(s-c)/(c*(s-h));D=(1-l)*m*(1+h)+l*(1-c*(w*h+(1-w)*s))
  a=-(1-l)*m*h*h/(1-h)-l*c*w*h;z=-l*c*(1-w)*s
  assert 0<l<1 and 0<w<1 and a<0 and z<0 and D+a+z>Q('.067')
  T=P.apply(D,{h:a,s:z}); Y=P.C+P.dot(P.p,T)-3*m;U=[add(k,q) for k,q in zip(P.K,T)]
  b=sum(dx*av(q) for dx,q in zip(P.dx,U));zz=[add(q,[-b]) for q in U]
  r2=P.dot(zz,zz);zi=max(sum(abs(v) for v in q) for q in zz)
  assert r2<Q('4e-12') and zi<Q('.000342')
  G=P.dot(F,U);d=-sig*Q('5e-6');side=Y+2*d*G+3*nn*d*d
  assert side<Q('-6.45e-13')
  if m==mt:assert Y<Q('-1.68e-15')
  print('m, lambda-side; side upper, residual^2, sup upper, diagonal surplus',str(m),sig,float(side),float(r2),float(zi),float(D+a+z))
e=Q('2e-6')/Q('.039')
assert e<Q('.000052') and (4*e+Q('.000342'))/Q('.067')<Q('.009')
lb=min(min(sum(row[k]*Q(comb(i,k),comb(7,k)) for k in range(i+1)) for i in range(8)) for row in P.p)
assert lb>Q('.566') and P.n<Q('1.05') and P.n-P.fold(h)>Q('.045') and 3*e<Q('.045')
print('trial lower Bernstein, joint distance upper, uniform pointwise difference upper',float(lb),float(e),float((4*e+Q('.000342'))/Q('.067')))
