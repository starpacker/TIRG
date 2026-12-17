"""Clock inputs independent of the discarded 053 sample and 03R.3 prefix table.
The distant (>=.256) 338 ceilings require an independent dominance certificate.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys,os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'clock'),str(root.parent/'goal03r18')]
from normal import cdf,step,iv,R,rr,seed,grid_up
import clock as c18
mu=F('.113344')
def variance_grid():
    # Cauchy for the absolute value, followed by the exact convex lower hull.
    from math import isqrt
    levels=dict(c18.excess)
    for i in range(160,256):
        x=F(i,1000)
        a=mu-x
        z=(a*a+4096*F('2.413e-7'))*10**32
        u=F(1+isqrt(z.numerator//z.denominator),10**16)
        assert u*u*10**32>z
        levels[x]=(a+u)/2
    knots=[]
    for a,b in sorted(levels.items()):
        while len(knots)>1:
            (x,y),(X,Y)=knots[-2:]
            if (Y-y)*(a-X)<(b-Y)*(X-x):break
            knots.pop()
        knots.append((a,b))
    return [(x,y,u,v,seed((u-v)/(y-x))) for (x,u),(y,v) in zip(knots,knots[1:])]
def setup(mode='fresh'):
    global grid
    assert 'calendar_bound' not in sys.modules
    if mode=='fresh':
        sys.path.insert(0,str(root/'gibbs_fix'))
        import law_new
        grid=law_new.grid
    else:
        assert mode=='variance'
        grid=variance_grid()
    assert grid[0][0]<=F('.256') and grid[-1][1]==F('3.008')
    prev=F(1)
    for x,y,u,v,z in grid:
        assert x<y and u>v>0 and z>0 and z<18*step
        assert (u-v)/(y-x)<=prev
        prev=(u-v)/(y-x)
    assert all(r[1]==s[0] and r[3]==s[2] for r,s in zip(grid,grid[1:]))
    # The imported low-level deterministic formulas expect this module name.
    sys.modules['calendar_bound']=sys.modules[__name__]
    print('D calendar, grid size, first entry',mode,len(grid),grid[0],flush=True)
    check()
def check():
    assert 'law' not in sys.modules
    assert not any('research053' in str(getattr(m,'__file__','')) for m in tuple(sys.modules.values()))
    assert sys.modules['calendar_bound'] is sys.modules[__name__]
if __name__=='__main__':setup(sys.argv[1])
