"""Project each centered Hodge-force kernel on the free-leg momentum and input energy."""
import sys,json
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'hodge_force'))
import transfer as t
from transfer import (np,F,upper,fac,comb,combinations,counts,codes,modes,orbits,keys,inv_q,channels,up)
assert __debug__ and t.here==here.parent/'hodge_force' and not t.c.raw
grid=10**16
def run():
    t.c.verify_projection()
    out={}
    for n in range(5):
        if n:
            ids,z,mass=channels(n)
        else:
            ids=np.empty((1,0),np.int64)
            z=np.array([t.ball.index(t.c.O)],np.int64)
            mass=np.array([upper(t.c.kernel(t.c.O,())**2)])
        for j in range(n+1):
            m=n-j
            B=np.zeros((m+1,3,1+9*j,len(keys)),np.int64)
            for w in combinations(range(n),j):
                gs=tuple(i for i in range(n) if i not in w)
                val=up(mass*upper(F(comb(n,j))))
                for i in gs:val=up(val*inv_q[ids[:,i]])
                shift=codes[ids[:,w]].sum(1)
                e=modes[ids[:,w]].sum(1)//9
                for h in range(m+1):
                    a=up(val*upper(F(1,comb(m,h))))
                    q=up(a*grid)
                    assert min(q)>=0 and max(q)<2**62
                    r=np.ceil(q).astype(np.int64)
                    tot=sum(map(int,r))
                    for free in combinations(gs,h):
                        c=codes[ids[:,free]].sum(1)
                        for i,lab in enumerate([c,c+shift,c-codes[z]]):
                            ix=orbits[lab]
                            assert min(ix)>=0 and int(B[h,i].sum())+tot<2**62
                            np.add.at(B[h,i],(e,ix),r)
            out[f'{j}_{m}']=[[[u,v,k,mat[u,v,k]] for u,v,k in zip(*np.nonzero(mat))] for mat in B]
    return dict(grid=grid,counts=counts,blocks=out)
if __name__=='__main__':print(json.dumps(run(),default=int,separators=(',',':')))
