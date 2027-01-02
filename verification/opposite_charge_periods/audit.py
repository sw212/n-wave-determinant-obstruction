"""Independent exact audit: direct folded norms, distance primitive and residual polynomials, and a direct Bernstein system. No imports from the two certificate scripts."""
from fractions import Fraction as Q
from math import comb
from bisect import bisect_right
from pathlib import Path
import ast
BASE=Path(__file__).parent
def add(*a):return [sum((v[i] for v in a if i<len(v)),Q(0)) for i in range(max(map(len,a)))]
def sc(a,t):return [t*z for z in a]
def mul(a,b):return [sum((x*b[k-i] for i,x in enumerate(a) if 0<=k-i<len(b)),Q(0)) for k in range(len(a)+len(b)-1)]
def anti(a):return [Q(0)]+[v/(i+1) for i,v in enumerate(a)]
def av(a):return sum(anti(a))
def aff(a,u,v):
 return [v**i*sum(a[k]*comb(k,i)*u**(k-i) for k in range(i,len(a))) for i in range(len(a))]
class Trial:
 def __init__(self,E,cs):
  self.E=E; dx=self.dx=[b-a for a,b in zip(E,E[1:])];cs=[[Q(x) for x in z] for z in cs]
  assert all(min(sum(row[k]*Q(comb(i,k),comb(len(row)-1,k)) for k in range(i+1)) for i in range(len(row)))>0 for row in cs)
  mass=sum(d*av(row) for d,row in zip(dx,cs));self.p=p=[sc(z,1/mass) for z in cs]
  assert sum(d*av(z) for d,z in zip(dx,p))==1
  # Different construction from the S30 raw-moment path: Kp solves y''=2p,
  # y'(0)=-1 and y(0)=int xp(x). Work in local unit coordinates.
  y=sum(d*av(mul(z,[a,d])) for a,d,z in zip(E,dx,p));slope=Q(-1);self.K=[]
  for d,z in zip(dx,p):
   pot=add([y,d*slope],sc(anti(anti(z)),2*d*d));self.K.append(pot);y=sum(pot);slope+=2*d*av(z)
  assert slope==1
  self.n=self.dot(p,p);self.C=self.dot(self.K,p)
 def dot(self,a,b):return sum(d*av(mul(x,y)) for d,x,y in zip(self.dx,a,b))
 def sub(self,L,H,k=0):
  if not 0<=(L+H)/2+k<1:return [Q(0)]
  i=bisect_right(self.E,(L+H)/2+k)-1
  assert self.E[i]<=L+k<=H+k<=self.E[i+1]
  return aff(self.p[i],(L+k-self.E[i])/self.dx[i],(H-L)/self.dx[i])
 def fold(self,s):
  # Partition [0,s] at actual discontinuities of both summands.
  cuts=sorted({Q(0),s}|{e-k for k in [0,s] for e in self.E if 0<e-k<s})
  a=Q(0)
  for L,H in zip(cuts,cuts[1:]):
   z=add(self.sub(L,H),self.sub(L,H,s));a+=s*(H-L)*av(mul(z,z))
  return a
 def apply(self,diag,shifts):
  g=[]
  for d,(L,H) in enumerate(zip(self.E,self.E[1:])):
   g.append(add(sc(self.p[d],diag),*(sc(self.sub(L,H,k),v) for s,v in shifts.items() for k in (-s,s))))
  return g
 def residual(self,T):
  z=[add(K,t) for K,t in zip(self.K,T)];mean=sum(d*av(k) for d,k in zip(self.dx,z))
  return self.dot(z,z)-mean**2
def lower(P,mu,lam,lo,gg):
 c=1-mu;w=(1-c/s)/(c/h-c/s)
 assert 0<w<1 and w/h+(1-w)/s==1/c
 diag=(1-lam)*mu*sum(t*(1+x) for x,t in lo.items())+lam*(1-c*(w*h+(1-w)*s))
 off={x:-(1-lam)*mu*t*x*x/(1-x) for x,t in lo.items()};off[h]-=lam*c*w*h;off[s]=-lam*c*(1-w)*s
 T=P.apply(diag,off);r=P.residual(T);Y=P.C+P.dot(P.p,T)-3*mu
 return Y,r,Y-r/gg
def slacks(P,c,periods):
 charge=P.n-P.fold(h)
 out=[3-P.n-P.C-charge-c*(3-P.fold(x)-charge/x) for x in periods]
 assert 0<=charge<3-P.n-P.C
 return out
def bern(f,a,b,d=17):
 # Recover Bernstein coefficients using d+1 exact linear equations in that
 # basis (rather than finite differences/power-basis conversion).
 xs=[Q(i,d) for i in range(d+1)]
 M=[[comb(d,j)*x**j*(1-x)**(d-j) for j in range(d+1)]+[f(a+(b-a)*x)] for x in xs]
 for i in range(d+1):
  k=next(k for k in range(i,d+1) if M[k][i]);M[i],M[k]=M[k],M[i]
  M[i]=[x/M[i][i] for x in M[i]]
  for k in range(d+1):
   if k!=i:M[k]=[x-M[k][i]*y for x,y in zip(M[k],M[i])]
 return [row[-1] for row in M]
h,r,q,s=Q('.5'),Q('.84'),Q('.842'),Q('.92')
def rows(name):return [list(map(int,l.split())) for l in (BASE/name).read_text().splitlines()]
def main():
 P=Trial([Q(i,500) for i in range(501)],rows('s30polys.txt'))
 l=Q('.0478');m=Q('.15744615674871');t=Q('.0032914545559253');v=Q('.1004954921208200')
 Y,Z,K=lower(P,m,l,{h:1-t-v,r:t,q:v},Q('.0122667'))
 assert Z<Q('9.564e-21') and K>Q('3.63071e-14')
 print('S30 exact signed lower surplus, squared residual:',float(K),float(Z))
 cp=2/Q('2.376099');sl=slacks(P,cp,[Q(1),h,r,q,s]);d0=Q('.822467033424113');alpha=P.n-P.fold(h)
 # d(density) BV discrepancy for J_s=s(n+2R_s). Direct folded norm at d0.
 sup=max(sum(map(abs,z)) for z in P.p)
 tv=abs(P.p[0][0])+abs(sum(P.p[-1]))+sum(abs(a[0]-sum(b)) for a,b in zip(P.p[1:],P.p))+sum(sum(map(abs,z[1:])) for z in P.p)
 eps=Q('1e-15');Jerr=eps*(3*P.n+2*sup*tv)  # |R| <= n
 sl.append(3-P.n-P.C-alpha-cp*(3-(P.fold(d0)-Jerr)-alpha/(d0+eps)))
 assert min(sl)>Q('1.43e-7')
 print('S30 independent six common-charge lower slacks:',*[float(v) for v in sl])
 E=[Q(0),1-s,s-h,h,h+1-s,s,Q(1)];cs=rows('s31polys.txt')
 assert cs==next(ast.literal_eval(t.value) for t in ast.parse((BASE/'s31.py').read_text()).body if isinstance(t,ast.Assign) and isinstance(t.targets[0],ast.Name) and t.targets[0].id=='cs')
 P=Trial(E,cs);m=Q('.15737789554043');l=Q('.14279053238086')
 Y,Z,K=lower(P,m,l,{h:Q(1)},Q('.04'));mh=Q('.15737789554051');mt=mh+Q('5e-9')
 assert Y>Q('7.83963e-14') and Z<Q('6.356e-20') and K>Q('7.83947e-14')
 sl=slacks(P,1-mh,[Q(1),h,s]);assert min(sl)>Q('7.28e-14')
 print('S31 exact signed surplus, residual and three slacks:',float(K),float(Z),*[float(v) for v in sl])
 def f(x):return mt*((1-x)*(3-P.n)-x*(P.n-P.fold(x)))-(1-x)*P.C
 for a,b,bound in [(Q('.80'),r,Q('-.0019204')),(r,q,Q('-.0026022'))]:
  B=bern(f,a,b);assert max(B)<bound
  # Check the recovered polynomial at a nineteenth distinct point.
  x=Q(13,31);assert sum(v*comb(17,k)*x**k*(1-x)**(17-k) for k,v in enumerate(B))==f(a+(b-a)*x)
  print('S31 direct Bernstein linear-system upper:',float(a),float(b),float(max(B)))
if __name__=='__main__':main()
