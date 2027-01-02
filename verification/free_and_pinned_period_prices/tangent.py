"""Exact algebraic calibrations of the tangent and recovery steps, not estimates of D."""
from fractions import Fraction as Q
import itertools

def dot(a,b):return sum(i*j for i,j in zip(a,b))
def mv(A,x):return [dot(r,x) for r in A]
def tr(A):return list(zip(*A))
def solve(A,b):
    M=[[Q(a) for a in row]+[Q(y)] for row,y in zip(A,b)]
    for i in range(len(b)):
        k=next(k for k in range(i,len(b)) if M[k][i])
        M[i],M[k]=M[k],M[i]
        M[i]=[x/M[i][i] for x in M[i]]
        for k in range(len(b)):
            if i!=k:M[k]=[x-M[k][i]*y for x,y in zip(M[k],M[i])]
    return [r[-1] for r in M]
def constrained_energy(A,L,v):
    """Primal saddle-point solve, without projections or inverse forms."""
    n,m=len(A),len(L)
    K=[list(row)+list(col) for row,col in zip(A,tr(L))]+[row+[0]*m for row in L]
    x=solve(K,[0]*n+v)[:n];assert mv(L,x)==v
    return dot(x,mv(A,x))
def check(k):
    n=4; mass=[1]*n; normal=[0,1,-1,0]; g=[2,k+1,3,k+4]
    # The columns span the mass-zero pinned tangent exactly.
    T=tr([[1,0,0,-1],[-2,1,1,0]]); u=[1,k,-1,2]
    A=[[Q((i+2)*(i==j))+Q(u[i]*u[j],11) for j in range(n)] for i in range(n)]
    AT=tr([mv(A,c) for c in tr(T)])
    QW=[[dot(x,y) for y in tr(AT)] for x in tr(T)]
    rhs=mv(tr(T),g); inv=solve(QW,rhs); D=dot(rhs,inv); assert D>0
    a=Q(k+1,17); f=mv(T,[x*a/D for x in inv]); energy=dot(f,mv(A,f))
    assert dot(mass,f)==dot(normal,f)==0 and dot(g,f)==a
    assert a*a/D==energy==constrained_energy(A,[mass,normal,g],[0,0,a])
    # Opposite normals with positive weights. Equalizing second-order
    # slacks must recover a common deficit equal to the weighted energy.
    w=Q(k+1,2*k+3); c=Q(5,6); B=Q(7,5)
    b1=Q(13-k,7); b2=(-energy-w*b1)/(1-w)
    n1=Q(1);n2=-w/(1-w)
    z=(b2-b1)/(n1-n2)
    assert b1+n1*z==b2+n2*z==-energy
    assert (2/c**2)*(energy/B)==2*a*a/(c*c*B*D)
for k in range(1,97):check(k)
# Independent interval and constant checks on the true-base bracket.
lo=Q('.721348');hi=Q('.721376');h=Q('0.5');s=Q('.92')
ends=[0,1-s,s-h,h,h+1-s,s,1]
breaks={q-r for q in ends for r in ends}
assert not any(lo<=v<=hi for v in breaks)
Du=4*Q('1.048')/(Q('.039')*lo**2)
assert Du<207
assert (Q('.2088')-Q('.006'))**2/(Q('.85')*207)>Q('.00023')
print('96 exact constrained quadratic minimizers agree by saddle-point and tangent-basis solves.')
print('96 opposite-normal second-order pin corrections reproduce the exact common slack.')
print('The crossing bracket contains no correlation breakpoint; rigorous D < 207 and free coefficient > 0.00023.')
