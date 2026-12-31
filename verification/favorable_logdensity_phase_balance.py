import numpy as np
r=np.random.default_rng(63099)
# Discrete rising-sun cross-check. Each bad start is within a run ending at an
# index with B=all-future maximum of a_i-p*i; variation pays p per bad step.
for j in range(2500):
    a=np.cumsum(r.exponential(size=300)*(r.uniform(size=300)<r.uniform()))+1.
    p=r.uniform(.02,5)
    b=a-p*np.arange(300); bad=b<np.maximum.accumulate(b[::-1])[::-1]
    assert p*sum(bad) <= a[-1]-a[0]+1e-9
    k=int(r.integers(1,21)); increments=a[2*k:]-a[:-2*k]
    assert increments.sum()<=2*k*(a[-1]-a[0])+1e-9
print("2500 finite-record and 2500 band-Fubini bounds checked; not actual spectra.")

# Exact lengths of forward-bad starts for a discontinuous log mass on
# nonuniform cells. The last jump is included and after it mass is constant.
from fractions import Fraction as F
from random import Random
gen=Random(20263106)
def pos(x):return max(x,F(0))
for j in range(420):
    n=gen.randint(4,16); t=[F(0)]; a=[F(0)]
    for i in range(n):
        t.append(t[-1]+F(gen.randint(1,17),7))
        a.append(a[-1]+F(gen.randint(0,19),11))
    p=F(gen.randint(1,31),8); delta=F(gen.randint(1,8),9); bad=F(0)
    for i in range(n):
        # At x in [t_i,t_i+1) check all future jump endpoints only.
        floor=min(t[k]-(a[k]-a[i])/p for k in range(i+1,n+1))
        bad+=pos(t[i+1]-max(t[i],floor))
    assert p*bad<=a[-1]-a[0]
    breaks=sorted({F(0),t[-1]}|{s for y in t for s in (y-delta,y+delta) if 0<s<t[-1]})
    area=F(0)
    for l,h in zip(breaks,breaks[1:]):
        mid=(l+h)/2
        area+=(h-l)*sum(a[k]-a[k-1] for k in range(1,n+1) if mid-delta<t[k]<=mid+delta)
    assert area==sum((a[k]-a[k-1])*pos(min(t[-1],t[k]+delta)-max(F(0),t[k]-delta)) for k in range(1,n+1))
    assert area<=2*delta*(a[-1]-a[0])
print("420 exact irregular step-measure forward bounds and 420 exact clipped Fubini identities.")
