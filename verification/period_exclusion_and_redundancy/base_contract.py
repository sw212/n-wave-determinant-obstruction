from audit import Trial,Q,h,s,rows,lower,slacks
P=Trial([Q(0),1-s,s-h,h,h+1-s,s,Q(1)],rows('s31polys.txt'))
assert P.n<Q('1.05') and P.n+P.C<3
m=Q('.15737789554043');l=Q('.14279053238086');g=Q('.04')
Y,Z,K=lower(P,m,l,{h:Q(1)},g)
assert Y>Q('7.83963e-14') and Z<Q('6.356e-20') and K>Q('7.83947e-14')
up=1-Q('.15737789554051');ss=slacks(P,up,[Q(1),h,s])
assert min(ss)>Q('7.28e-14')
assert 2/(1-m)>Q('2.3735432401013') and 2/up<Q('2.3735432401017')
print('trial surplus, squared residual, global surplus:',float(Y),float(Z),float(K))
print('three feasible original slacks:',*[float(v) for v in ss])
