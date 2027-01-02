"""Independent replay: interpolate jG on each chamber from integrals of the
square of the folded density. Neither overlap polynomials nor S36's direct
derivative routine is used; endpoints use measure theoretic integrals."""
from audit import Trial,Q,h,s,rows,add,av,mul,comb
P=Trial([Q(0),1-s,s-h,h,h+1-s,s,Q(1)],rows('s31polys.txt'))
def fold(j):
 ks=list(range(int(1/j)+1))
 cuts=sorted({Q(0),j}|{v-k*j for v in P.E for k in ks if 0<v-k*j<j})
 return sum(j*(b-a)*av(mul(z,z)) for a,b in zip(cuts,cuts[1:]) for z in [add(*(P.sub(a,b,k*j) for k in ks))])
alpha=P.n-fold(h)
tests=[(-1,'.48','.5','.3524'),(1,'.5','.500013','.3531'),(-1,'.721348','.721376','.2088'),(1,'.9199959','.92','.4369'),(-1,'.92','.9200092','.1925'),(1,'.9999922','1','.2488')]
N=17
def H(j):return j*(fold(j)-P.n)+(1-j)*alpha
for sign,lo,hi,limit in tests:
 a,b=Q(lo),Q(hi);dx=b-a
 for k in range(1,int(1/a)+1):
  assert not any(k*a<y-x<k*b for x in P.E for y in P.E)
 # Newton forward interpolation on z=i/N; reconstruct power coefficients in z.
 values=[H(a+dx*Q(i,N)) for i in range(N+1)]
 q=[Q(0)];basis=[Q(1)]
 for k in range(N+1):
  q=add(q,[v*values[0] for v in basis])
  values=[v-u for u,v in zip(values,values[1:])]
  basis=[v/(k+1) for v in mul(basis,[-k,N])]
 qprime=[k*v/dx for k,v in enumerate(q) if k]
 g=add(mul([a,dx],qprime),[-z for z in q])
 control=[sign*sum(g[k]*Q(comb(i,k),comb(N,k)) for k in range(i+1)) for i in range(N+1)]
 assert min(control)>Q(limit)*b*b
 print(lo,hi,'min signed derivative bound >',limit)
print('108 exact folded-square integrations; 108 independently reconstructed Bernstein controls.')
