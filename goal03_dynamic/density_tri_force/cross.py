"""Independent bare-polynomial endpoint checks and grouped-price integer checks."""
from budget import *
import runpy
baseline=types.SimpleNamespace(**runpy.run_path(str(dest.parent/'density_phase_force'/'audit.py')))
def expand(t):
    # Wholly uncontracted ordinary y monomials, y=X-.824e_0.
    m=F('2.974');b=F('.824')
    assert t!=c.Z
    yield bytes([t]),m-1-b*b/2
    def diff(v,u):
        return tuple(a-x for a,x in zip(v,u))
    for i,x in enumerate(c.X):
        y=diff(c.X[t],x)
        if y in c.id0:
            yield bytes([i,c.id0[y]]),-b/2-F(9,50)*sum(a*d for a,d in zip(x,y))
        for j,z in enumerate(c.X):
            w=diff(y,z)
            if w in c.id0:yield bytes([i,j,c.id0[w]]),F(-1,6)
def plain(idx,tag):
    z=Counter()
    j,l=target[:idx]+target[idx+1:]
    T=((target[idx],b''),)if tag=='F'else ((j,bytes([l])),(l,bytes([j])))
    for t,add in T:
        for h,v in expand(t):
            term=Counter({b'':v})
            for k in h+add:
                nextterm=Counter()
                for H,a in term.items():
                    nextterm[bytes(sorted(H+bytes([k])))]+=a
                    for i,d in enumerate(H):
                        if k+d==122:nextterm[H[:i]+H[i+1:]]+=a*F(500,c.q[k])
                term=nextterm
            z.update(term)
    return {h:y for h,y in z.items()if y}
def check(api,idx):
    inp,collect,_=bind(idx)
    point=adapt(baseline.point,direct=adapt(baseline.direct,inp=inp),collect=collect)
    for tag in ('F','G'):
        assert plain(idx,tag)==inp(tag)
        print('K',K[target[idx]],tag,len(inp(tag)),flush=True)
        point(api,tag)
if __name__=='__main__':
    assert __debug__
    with tempfile.TemporaryDirectory(prefix='tirg-tri-cross-')as d:
        api=rates.compile_at(d,True)
        try:
            for idx in range(3):check(api,idx)
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
