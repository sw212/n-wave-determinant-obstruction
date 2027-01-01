"""Odd-frequency tail check, two-lattice algebra and rational final enclosure."""
from fractions import Fraction as F
import math, cmath
pi=math.pi;t=pi*pi/72;d=6*t
def pos3(x): return max(x,0)**3/6
def tail(u,v,l,r,D):
    return pos3(r-u-D)-pos3(r-v-D)-pos3(l-u-D)+pos3(l-v-D)
N=1023
tests=0
for k in range(35):
    cut=[0.,.03,.22,.35,.47,.73,.92,1.]
    heights=[(k*(i+5)+i*i+3*k*k+1)%17 for i in range(7)]
    if k%4==0: heights[1:4]=[0]*3
    if k%6==0: heights[0]=heights[-1]=0
    norm=sum((b-a)*h for a,b,h in zip(cut,cut[1:],heights))
    cells=[(a,b,h/norm) for a,b,h in zip(cut,cut[1:],heights)]
    A=sum((b-a)*h*h for a,b,h in cells)
    C=2*sum(h*j*tail(a,b,l,r,0) for a,b,h in cells for l,r,j in cells)
    L=2*sum(h*j*tail(a,b,l,r,d) for a,b,h in cells for l,r,j in cells)
    R=sum(h*j*max(0,min(b,r-d)-max(a,l-d)) for a,b,h in cells for l,r,j in cells)
    # Jump formula for Fourier transform of a histogram; total variation yields tail bound.
    jumps=[cells[0][2]]+[cells[i][2]-cells[i-1][2] for i in range(1,len(cells))]+[-cells[-1][2]]
    TV=sum(map(abs,jumps))
    partial=0
    for n in range(3,N+1,2):
        omega=n*pi/d
        ft=sum(j*cmath.exp(1j*omega*x) for x,j in zip(cut,jumps))/omega
        partial+=2*t/d*(1-1/n**2)*abs(ft)**2
    remainder=C-t*(3-A)-2*t*R-2*L-partial
    assert -1e-10 <= remainder <= (2*t/d)*(TV*d/pi)**2/N+1e-10
    tests+=1
# Exact interval for pi via alternating series.
def at(x):
    y=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(26))
    return y,y+x**53/53
al,ah=at(F(1,5)); bl,bh=at(F(1,239))
tl,th=(16*al-4*bh)**2/72,(16*ah-4*bl)**2/72
dl,dh=6*tl,6*th
# 1-t-(1-6t)/12=11/12-t/2.
cl,ch=F(11,12)-th/2,F(11,12)-tl/2
assert 0<dh<cl<ch<1 and 6*tl>1/dl-1
assert F('2.35813532403368')<2/ch<2/cl<F('2.35813532403370')
# Exact rational surrogate t values: brute-force feasible original inequalities with one shared charge.
feasible=0
for T in [F(137,1000),F(1371,10000)]:
    D=6*T
    for i in range(11):
        e=F(i,300)
        U=1-T-e
        for g in range(8):
            z=F(g,16)
            for l in range(15):
                c=F(159+l,200)
                p=1+(1-D)/2-6*e
                if c<=U-(1-c)*z and c*p<=U+(c/D-1)*z:
                    assert c<=1-T-(1-D)/12
                    feasible+=1
assert feasible>0
print(f'{tests} nonuniform/disconnected histograms: spectral remainder after odd mode 1023 between zero and bounded-variation tail (floating tolerance 1e-10).')
print(f'{feasible} exact rational feasible shared-charge triples satisfy the bound; final method-output floor in (2.35813532403368,2.35813532403370).')
