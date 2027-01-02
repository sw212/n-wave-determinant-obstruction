"""S36: full positive period classification, using S34/S35 as theorem inputs."""
from audit import Trial,Q,h,s,rows,add,sc,av,comb
import direct as d
P=Trial([Q(0),1-s,s-h,h,h+1-s,s,Q(1)],rows('s31polys.txt'))
assert (P.C,P.n)==(d.C,d.n)
def local_bern(q):
 N=len(q)-1
 return [sum(q[k]*Q(comb(i,k),comb(N,k)) for k in range(i+1)) for i in range(N+1)]
cap=Q('.000005046')
for m in map(Q,['.1573778955404710','.1573778955404720']):
 for sig in [-1,1]:
  l=Q('.14279053238086')+sig*Q('1e-5');c=1-m;w=h*(s-c)/(c*(s-h));D=(1-l)*m*(1+h)+l*(1-c*(w*h+(1-w)*s));a=-(1-l)*m*h*h/(1-h)-l*c*w*h;z=-l*c*(1-w)*s;T=P.apply(D,{h:a,s:z})
  U=[add(k,q) for k,q in zip(P.K,T)];bar=sum(dx*av(q) for dx,q in zip(P.dx,U))
  upper=max(max(abs(v) for v in local_bern(add(q,[-bar]))) for q in U)
  assert upper<cap
  print('upper sup projected trial residual',float(upper))
R=Q('2.2e-7');ee=Q('.00009'); assert (4*R+cap)/Q('.067')<ee
tv=abs(P.p[0][0])+abs(sum(P.p[-1]))+sum(abs(a[0]-sum(b)) for a,b in zip(P.p[1:],P.p))+sum(sum(map(abs,r[1:])) for r in P.p)
assert max(max(local_bern(q)) for q in P.p)<Q('1.281') and tv<Q('5.868')
assert 1/Q('.067')+7*Q('1.282')+tv<30
assert 15*R+3*(30*ee)+3*R/Q('.48')**2<Q('.009') and 9*R+2*(30*ee)+3*R/h**2<Q('.006')
alpha=P.n-P.fold(h)
assert P.n+3*R<Q('1.048') and alpha-3*R>Q('.04538')
assert 1-Q('1.048')+(1/Q('.48')-1)*Q('.04538')>0
ints=[(-1,'.48','.5','.3524'),(1,'.5','.500013','.3531'),(-1,'.721348','.721376','.2088'),(1,'.9199959','.92','.4369'),(-1,'.92','.9200092','.1925'),(1,'.9999922','1','.2488')]
for sign,l,r,lim in ints:
 a,b=Q(l),Q(r);mid=(a+b)/2
 shifts=[1,2] if b<=h else [1]
 for k in shifts:assert not any(k*a<y-x<k*b for x in d.E for y in d.E)
 J=[0]+d.add([d.n],*(d.scale(d.aff(d.overlap(k*mid),0,k),2) for k in shifts))
 num=d.add([-alpha],[0,0]+[k*v for k,v in enumerate(J) if k])
 B=d.bern(d.scale(num,sign),a,b);lo=min(B)/(b*b);assert lo>Q(lim)
 print('trial derivative sign, interval, directed lower bound',sign,l,r,lim,float(lo))
print('All positive periods: jointly admitted (0,chi], {.92}, [1,infinity); chi in (.721348,.721376).')
