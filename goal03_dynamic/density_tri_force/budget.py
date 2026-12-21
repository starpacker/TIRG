"""Validated intervals for the original B triad, K sorted, unshifted physical drift.
Rebind the endpoints of the A single-mode interval code in private globals.
"""
from pathlib import Path
import sys,types
dest=Path(__file__).resolve().parent
sys.path.insert(0,str(dest.parent/'density_phase_force'))
import packet, rates
from packet import *
target=tuple(c.id0[v] for v in ((1,0,0),(1,1,0),(-2,-1,0)))
assert tuple(K[i] for i in target)==(9,18,45) and c.mom(target)==c.zero
@cache
def tri(idx,tag):
    leg=target[idx]
    j,l=target[:idx]+target[idx+1:]
    assert 122-j!=l
    out=Counter()
    def add(i,s=None):
        v=bytes() if s is None else bytes([s])
        for r in range(4):
            for u,b in c.vertex(i,b'',r):
                out[bytes(sorted(v+u))]+=b
            if s is not None and r:
                for u,b in c.vertex(i,v,r-1):out[u]+=b
    if tag=='F':add(leg)
    else:
        assert tag=='G'
        add(j,l);add(l,j)
    kernel={h:F(x,c.B)for h,x in out.items()if x}
    assert all(0<len(h)<=(3 if tag=='F'else 4) and c.mom(h)==c.X[leg if tag=='F'else 122-leg] for h in kernel)
    return kernel
def adapt(fn,**patch):
    assert not fn.__closure__ and set(patch)<=set(fn.__code__.co_names)
    return types.FunctionType(fn.__code__,dict(fn.__globals__,**patch),fn.__name__,fn.__defaults__)
def bind(idx):
    inp=lambda tag:tri(idx,tag)
    build=adapt(packet.package,inp=inp)
    collect=adapt(rates.collect,t=target[idx],package=build)
    run=adapt(rates.run,collect=collect)
    return inp,collect,run
def evaluate(api,idx,n):
    inp,collect,run=bind(idx)
    def cell(l,r):
        D={tag:run(api,tag,l,r) for tag in ('F','G')}
        return dict(F=D['F']['mu'],G=D['G']['mu'],F4=D['F']['mu4']),D
    whole,full=cell(F(),F(1))
    print(idx,'whole',whole,flush=True)
    rows=[];table=[]
    for i in range(n):
        row,detail=cell(F(i,n),F(i+1,n))
        print(idx,i,row,flush=True)
        rows.append(row);table.append(detail)
    return dict(mode=list(c.X[target[idx]]),K=K[target[idx]],n=n,whole=whole,full=full,rows=rows,table=table)
def verify(n):
    with tempfile.TemporaryDirectory(prefix='tirg-tri-force-') as d:
        api=rates.compile_at(d)
        try:
            for idx in range(3):
                z=evaluate(api,idx,n)
                path=dest/f'k{z["K"]}.json'
                if '--store' in sys.argv:
                    assert n==8
                    with path.open('x',encoding='ascii') as f:json.dump(z,f,indent=1);f.write('\n')
                elif path.exists():
                    ref=json.loads(path.read_bytes())
                    if n:assert ref==z
                    else:assert ref['full']==z['full']
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
if __name__=='__main__':
    assert __debug__
    verify(0 if '--quick' in sys.argv else 8)
