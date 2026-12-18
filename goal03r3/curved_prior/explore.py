"""Design varying the density support. No official inputs."""
from pathlib import Path
import os,sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'visible/common'))
import rows as m
import numpy as np
def explore():
    p,point=m.prepare()
    rng=np.random.Generator(np.random.PCG64DXSM(401408881))
    data=[m.pair2(point(m.field(rng,512))) for _ in range(32)]
    cat=list(map(np.concatenate,zip(*data)))
    for b,a in ((.17,4),(.14,6),(.2,3),(.22,4),(.19,5),(.15,5),(.16,7),(.2,7),(.19,7),(.13,10),(.175,9)):
        for k in (410,480):
            m.b,m.a,m.k=b,a,k
            for tau in (.76,.81,.86,.91,.96,1.01,1.09):
                m.tau=tau
                p2,fn=m.cone()
                y=m.prices(cat,fn)
                cost=1.e6*y.mean()/1.273
                print(b,a,k,tau,round(cost,2),round(cost+tau*250+(6 if k==410 else 1.4)*a*b/.68,2),round(y.max(),6))
if __name__=='__main__':explore()
