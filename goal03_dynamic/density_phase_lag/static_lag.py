"""One exact ordered exposure integral added to the stationary current. No propagation truncation here."""
from pathlib import Path
import numpy as np,sys,ctypes as ct,json,hashlib
from functools import cache
here=Path(__file__).resolve().parent
for name in ('density_phase_time','density_phase_current'):sys.path.insert(0,str(here.parent/name))
import transfer as tr
import graph as gr
from graph import c,F,Graph,Counter
q=tr.q
X=(tr.modes['c'],);Y=tuple(tr.modes[v]for v in 'add')
a,b=[sum(q[p]for p in W)for W in (X,Y)]
K=tr.kernels(a,b)[0]
@cache
def ratio(rate):
    # For 0 <= rate*h <= 1.68 Taylor remainders are alternating from degree 22 onward.
    lo,hi=tr.simplex(a,b,rate)
    lb=lo*500000/K[1];ub=hi*500000/K[0]
    s=round((lb+ub)*2**51)
    assert 0<s<1100*2**52 and max(abs(v-s)for v in (lb*2**52,ub*2**52))<1
    return s
def data(W):
    H=[W];coef=[[0,0]]
    for h,v in sorted(tr.marked(W,1).items()):
        if not v:continue
        H.append(h)
        assert abs(v)<5
        coef.append([round(v*2**58),ratio(sum(q[p]for p in h))])
    return b''.join(bytes(c.id0[p]for p in h).ljust(7,b'\0')+bytes([len(h)])for h in H),np.asarray(coef,'i8')
def create(lib,pair=None):
    (A,x),(B,y)=(data(X),data(Y)) if pair is None else pair
    p=ct.c_void_p;j=ct.c_int
    lib.core.argtypes=[j,j,p,p,p,p,j]
    lib.compress.argtypes=[p,p]
    n=lib.core(len(x),len(y),A,B,x.ctypes.data,y.ctypes.data,7000000)
    assert n>0,n
    keys=np.empty(n,'u8');z=np.empty((n,2),'i8')
    m=lib.compress(keys.ctypes.data,z.ctypes.data)
    assert 0<m<=n
    print('entries',len(x),len(y),n,m,file=sys.stderr,flush=True)
    return keys[:m],z[:m],n
def encode(h):
    x=0
    for t in h:x=(x<<7)+t
    return (len(h)<<56)+x
def decode(key):
    n=key>>56
    return bytes((key>>(7*i))&127 for i in reversed(range(n)))
def values(Z):
    # Assembly into binary64 for a proposal only.
    return (Z[:,1].astype('d')*64+Z[:,0].view('u8').astype('d')/2**58)
def from_core(low,hi):
    with gr.library('../density_phase_lag/shift')as lib:
        T,S,count=create(lib)
        if hi:
            with (hi/'lag.npz').open('xb')as f:np.savez(f,keys=T,grid=S)
        V=values(S)
        masses={}
        for n in range(9):
            k=(T>>56)==n
            masses[n]=[int(k.sum()),float(np.max(abs(V[k]))) if k.any()else 0.]
        d=int(np.searchsorted(T,7<<56))
        low0={decode(int(u)):float(v)for u,v in zip(T[:d],V[:d])}
        G=Graph(lib)
        raw=gr.prepare()
        next(raw)
        key,src=next(raw)
        assert key=='c'
        A=Counter(src);A.update(low0)
        x,note=G.solve(A)
        if hi:
            with (hi/'lag_x.npy').open('xb')as f:np.save(f,x)
        return dict(mass=masses,count=count,words=len(T),direct=low0.get(b'',0.),result=note)
if __name__=='__main__':print(json.dumps(from_core(None,Path(sys.argv[1])if len(sys.argv)>1 else None),indent=1))
