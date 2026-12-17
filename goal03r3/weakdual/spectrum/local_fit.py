"""Candidate layer splits only. Confirm with local.py before use."""
from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec
here=Path(__file__).resolve().parent
spec=spec_from_file_location('local_18',here.parents[2]/'goal03r18/clock.py')
clock=module_from_spec(spec)
spec.loader.exec_module(clock)
F,probability=clock.F,clock.probability
import numpy as np
from scipy.special import ndtr,ndtri
from functools import lru_cache
@lru_cache(None)
def profile(D,n):
    grid=np.arange(40,int(float(D)*100)+1)
    a=np.exp(grid/3200)
    p=np.array([float(probability(F(int(x),100))) for x in grid[:-1]])
    q=-ndtri(p/2)
    t=np.arange(1,n)[:,None]*(float(D)/32)
    b=2*np.sqrt(t)
    hit=np.exp(t)*(ndtr(b-q)+ndtr(-b-q))
    w=np.minimum(2.106*p**.375,2.559*p**.4)
    bound=hit+w**2+2*.015*p**.4*np.sqrt(hit)
    eps=np.column_stack(((np.diff(a)*bound)[:,::-1].cumsum(axis=1)[:,::-1],np.zeros(len(hit))))
    return a,eps,grid

def fit(D,n,v):
    c,eps,grid=profile(D,n)
    # Initial split = actual cap
    ix=np.full(n-1,len(c)-1)
    for it in range(15):
        d=np.r_[1.,np.zeros(n-1)]
        for i,j in enumerate(ix):d[i+1]=1+c[j]*d[i]
        total=v+np.sum(eps[np.arange(n-1),ix]/(d[:-1]*c[ix]))
        loss=d[-1]*total
        # Approximate discrete increments of the budget for each factor.
        g=total
        for i in range(n-2,-1,-1):
            j=ix[i]
            fees=g*d[i]*c+d[-1]*eps[i]/(d[i]*c)
            ix[i]=np.argmin(fees)
            g=c[j]*g-d[-1]*eps[i,j]/(c[j]*d[i]**2)
    return grid[ix],loss

if __name__=='__main__':
    for a in [2e-4,3e-4,4e-4,5e-4,8e-4]:
        grid,v=fit('.9',48,64*a*a)
        old=8*a*np.sqrt(sum(np.exp(np.arange(48)*.9/32)))
        print(a,grid,old,np.sqrt(v),np.sqrt(v)/old)
