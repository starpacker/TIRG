"""Pre-sample screen. No use in the population price."""
import sys
from pathlib import Path
import numpy as np
from pilot import W,GRID,Gate,Q
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'density_mh_visible'))
from support import combined
def rows():
    for k in (2,3,4,5):
        for a in (10,6,4):
            yield k,a,W
    for w in ((33,7,15,9,20,1,15),(25,5,20,8,26,1,15),(55,5,10,6,15,1,8),(32,5,15,5,32,1,10),
              (36,5,15,4,22,1,17),(37,4,18,5,20,1,15),(30,5,20,5,23,2,15),(30,3,25,3,25,1,13)):
        assert sum(w)==100
        yield 5,10,np.asarray(w)/100.
def run(n=1536):
    g=Gate(15)
    x=np.random.default_rng(3724802381).standard_normal((n,123))/np.sqrt(Q+.6)
    try:
        for k,r,wt in rows():
            grid=np.r_[np.arange(.10,.35,.005),np.arange(.35,.7,.01),np.arange(.7,1.5,.025),GRID[GRID>=1.5]]
            d,i=g.run(x,k,r,grid=grid,weights=wt)
            y=np.where((i<0).any(1),0.,grid[i.max(1)]+.002)
            def score(t):
                a=d[:,0]*np.maximum(y-t,0)**2
                hist=1.29238e-6*r+t*.000532472+.001885874*np.sqrt(a.mean()/.62632568)
                return hist,t,a.max()
            hh,t,m=min(score(t) for t in np.arange(.12,.275,.005))
            print('%d %2d'%(k,r),wt,*(round(z,3)for z in [t,m,hh*1e6,float(combined(str(float(hh)),k,'B')**2)*1e6]),flush=True)
    finally:g.close()
if __name__=='__main__':run()
