"""S37 consistency replay (exact rationals). Geometry/calibration checks only;
the variational proof, in particular existence of the tangent, is analytic."""
from fractions import Fraction as Q
import itertools
h,s=Q(1,2),Q(23,25); lo,hi=Q('.721348'),Q('.721376')
bounds=[0,1-s,s-h,h,h+1-s,s,1]
breaks={Q(a)+b for a in bounds for b in [0,h,-h,s,-s]}
assert all(not lo<=b<=hi for b in breaks) and 2*lo>1
assert min(abs(b-u) for b in breaks for u in (lo,hi))>Q('.018')
assert 2*lo*(Q('.566')-Q('.009'))>Q('.80')
# all true dual weights stay positive throughout a convenient larger box.
for c in [Q('.84'),Q('.85')]:
 for l in [Q('.1427'),Q('.1429')]:
  m=1-c;b=(c/h-1)/c;w=h*(s-c)/(c*(s-h))
  W=[(1-l)*b,(1-l)*(1-b)+l*w,l*(1-w)]
  assert sum(W)==1 and min(W)>Q('.12') and 1-b==m/c
  for n,C,Jh,Js,al in itertools.product([Q(0),Q(1,3)],repeat=5):
   F=3-n
   U=F-C+(c-1)*al-c*(3-n);H=F-C+(c/h-1)*al-c*(3-Jh);S=F-C+(c/s-1)*al-c*(3-Js)
   A=C-m*(F-(n-Jh));B=C+n-3*m-c*(w*Jh+(1-w)*Js)
   assert W[0]*U+W[1]*H+W[2]*S==-(1-l)*A-l*B
   assert H-U==c*(al-n+Jh)
for k in map(Q,['.2088','.4369','.1925','.2488']):assert k-Q('.006')>Q('.18')
print('128 exact dual-slack calibrations; all chart weights above .12 at corners.')
print('Every pinned-gradient cut misses the crossing by more than .018.')
print('Crossing gradient jump exceeds .80; four transferred slope margins exceed .18.')

