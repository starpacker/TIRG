"""Burnside cardinalities of zero-momentum full symmetric powers."""
import sys
from pathlib import Path
here1=Path(__file__).resolve().parent
sys.path.insert(0,str(here1.parent/'density_oct_check'))
from independent import *
def count():
    L=43
    a=L**3//2
    z=np.zeros((8,L**3),dtype='int64')
    t=[]
    for action in G:
        z.fill(0)
        z[0,a]=1
        for cycle in cycles(action):
            n=len(cycle)
            if n>7:continue
            x,y,w=total(cycle)
            p=x+L*y+L**2*w
            u,v=max(0,p),max(0,-p)
            end=L**3-abs(p)
            for j in range(n,8):
                z[j,u:u+end]+=z[j-n,v:v+end]
        t.append(z[6:8,a].tolist())
    ranks=np.sum(t,axis=0)
    assert not any(ranks%48)
    return dict(fixed=t,orbits=(ranks//48).tolist(),oriented=t[G.index(bytes(range(256)))])
if __name__=='__main__':print(json.dumps(count(),indent=1))
