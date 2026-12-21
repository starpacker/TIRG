"""Common lag profile with A=i and b=min V. Marker is unique earliest."""
from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_lag_four'))
from tighter import *
from hashlib import sha256
from scipy.sparse import csr_matrix
from itertools import product
def branches():
    N=f.Nodes(10)
    for E,src in groups().items():
        if code(E)in ('dd','da'):continue
        root=base/code(E)
        vals=[(c,m,tuple(r))for c,m,r in json.loads((root/'vals.json').read_bytes())]
        T0,nu=assign(E,src,vals,N)
        g=defaultdict(lambda:np.zeros_like(next(iter(T0.values()))))
        mark=set()
        for (t,p,e),value in T0.items():
            if sum(x==0 for i,x in e)!=1:continue
            m=next(j for j,(i,x)in enumerate(e)if x==0)
            mark.add(e[m][0]);g[p,e,m]+=value
        assert len(mark)==1
        i=mark.pop()
        V=list(E);V.remove(i)
        assert len(V)==len(set(V))
        yield E,i,tuple(V),g
def moments(p,e,j,mask,rates):
    # Same split of the last exposure cell as density_lag_sum/joint.py.
    N=f.Nodes(10)
    lag=(np.arange(4)[:,None]+N.u).reshape(-1)
    if len(e)>1:return common(p,e,j,mask,rates,p+N.u,lag)*N.w
    assert e[0][1]==0
    C=np.zeros((len(rates),40,N.n))
    C[:,:10*p]=common(p,e,j,mask,rates,p+N.u,lag[:10*p])*N.w
    for s,u in enumerate(N.u):
        y=u+(1-u)*N.u
        L=legendre.legvander(2*y-1,N.n-1)@N.inv
        v=common(p,e,j,mask,rates,p+y,np.array([p+u]))
        C[:,p*10+s]=(v[:,0]*(1-u)*N.w)@L
    return C
def profile(g,V):
    # labels are (m,K) on the fourth input, excluding the reverse mark i.
    tags=[(m,K)for m in range(6,10)for K in range(1,9*m+1)]
    rates=np.array([m*2.974+9*K for m,K in tags])
    T=np.vstack(list(g.values()))
    lag=np.stack([np.concatenate([moments(*k,mask,rates)for k in g],axis=-1)for mask in range(1<<len(V))])
    assert np.all(lag[:,:,30:]==0)
    v,r=np.linalg.qr(T.T,mode='reduced')
    m=lag.reshape(-1,len(T))@r.T
    u,s,vh=np.linalg.svd(m,full_matrices=False)
    return tags,(u*s).reshape(*lag.shape[:3],-1),v@vh.T,s
if __name__=='__main__':
    for E,i,V,g in branches():
        _,t,v,s=profile(g,V)
        print(code(E),code((i,)),t.shape,v.shape,s[:18],flush=True)
