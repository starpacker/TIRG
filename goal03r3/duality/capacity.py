"""Total variation of the auxiliary bounded-action transfer at the film endpoints."""
from pathlib import Path
import sys
from fractions import Fraction as F
from functools import lru_cache
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/'clock'),str(here.parents[1]/'goal03r18')]
from normal import R,iv,rr,seed,grid_up,cdf,step
from clock import probability
sqrt=iv.sqrt
@lru_cache(None)
def z(x):
    p=probability(x)
    a=seed(p)-3
    assert a>0 and 2*cdf(a)>=rr(p)
    return a
@lru_cache(None)
def tail(k,t):
    v=grid_up(sqrt(2*rr(t)))
    assert R(v-3)/step<=sqrt(2*rr(t))
    # Upper bound for the two normal tails separately.
    return cdf(k-v)+cdf(k+v-3)
def endpoint(total,start=0,den=100):
    t=F(total)
    levels=[F(j,den) for j in range(int(t*den),3*den+1)]
    assert levels[0]==t
    weights=[(sqrt(rr(b))-sqrt(rr(a)))/(8*sqrt(iv.pi)) for a,b in zip(levels,levels[1:])]+[R(1)]
    ans=[R(0)]
    for i in range(64):
        term=sum(p*tail(z(k),t*i/64) for k,p in zip(levels,weights))
        ans.append(ans[-1]+term)
    return ans
def show(t):
    a=endpoint(t)
    s=R('.100748')
    m=R('4.2')
    # Passive exact exponential radial domination.
    c=R(t)
    loss=m*(a[48]+a[64])+sqrt(2)*s*iv.exp(-m/(2*s))*(iv.exp(c)+iv.exp(c*3/4))
    # (P_n-P_m)^2 <= P_n^2+P_m^2
    second=s**2*sqrt(R(24))*(iv.exp(c)+iv.exp(c*3/4))+m**2*a[64]
    # Center P-Pbar in L4 for both endpoints, plus a coupling with the passive film.
    # The simple bound above does not require any dependence assumption.
    print(t,'TV and mean fee, second upper',*(float(x.b) for x in (a[48],a[64],loss,second)),flush=True)
    return loss,second
if __name__=='__main__':
    for t in ('.8','.9','1.0'):
        show(t)
