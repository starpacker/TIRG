"""No-contact squared-tree diagnostic. Neither an upper nor a lower estimate of the physical mean."""
from scan import *
from collections import defaultdict
from math import sqrt
sys.path.insert(0,str(home.parent/'density_mark'))
import pilot as p
def reference():
    tot=0
    for D,w in z.partitions(2).items():
        n=0;f=1
        for i,d in enumerate(D):
            n+=len(d)
            f*=n+2*i
        tot+=f*len(w)
    return tot
def signed(N,b,G,words):
    idx=np.flatnonzero(np.any(b['count'],axis=1))
    if not len(idx):return
    H=tuple(sorted(v for v,r in next(iter(words))[1]))
    S=defaultdict(lambda:np.zeros((N.n,len(idx))))
    y0=[(int(ranks[i//152]),int(ranks[i%152]))for i in idx]
    for (cell,early,low,off,u),v in words.items():
        assert H==tuple(sorted(k for k,r in early))
        x=off+sum((cell-l)*z.q(k)for k,l in early)
        y=u+sum(z.q(k)for k,l in early)
        val=float(v)*1e6*p.h*np.exp((x+N.u*y)/z.D)
        O=np.array([N.ordered(low,w)for w in y0])
        S[cell,early]+=O.T*val[:,None]
    end=0.
    for (cell,early),A in S.items():
        R=sum(z.q(k)for k,l in early)/z.D
        d=sum(z.q(k)*(cell-l)for k,l in early)/z.D
        end+=(N.w*np.exp(-d-N.u*R))@A
    _,marks,_=N.reverse(H,range(len(idx)),dict(S),check=False)
    mass=b['f'][idx]*np.array([prod(range(1,2*j,2))for j in range(7)])[None,:]
    # Same labelled tree and same active arrivals on a segment have the same
    # marker slot. Distinct marker times/labels stay separate.
    return (end*end@mass)/prod(p.q(k)for k in H), {
        p.shape_name(*key):(X**2@mass)/prod(p.q(k)for k,r in key[1])for key,X in marks.items()},len(idx)
def run():
    N=p.Nodes(10)
    counts=Counter()
    total=np.zeros(7);series=defaultdict(lambda:np.zeros((N.n,7)))
    hits=0
    with library() as api:
        for g,w in z.partitions(2).items():
            if not g[0]:continue
            b=visit(api,2,g,1)
            for k,x in enumerate(b['count'].sum(axis=0)):counts[k]+=len(w)*int(x)
            y,marks,n=signed(N,b,g,w)
            total+=y
            for key,t in marks.items():series[key]+=t
            hits+=n
    assert reference()==counts[6]
    assert [counts[k]for k in range(7)]==json.loads((home/'count0.json').read_bytes())['all']
    T=np.array([sum(N.w@np.sqrt(val)for k,val in series.items()if k[0]==a)for a in 'acd'])
    wt=np.array([6,24,12]);K=np.array([9,45,18]);xi=4*K/(K+p.m)**2
    diag=np.sqrt((T*T/(wt*xi)[:,None]).sum(axis=0))
    assert min(diag)>0
    scale=[float(json.loads((home.parent/'density_mark_delta/move.json').read_bytes())['result']['total'])]
    f=diag/diag[4]
    row=dict(disclaimer='Diagonal statistic. No confidence or sign implication.',rate_bins=hits,marks=len(series),
        endpoint_scale=np.sqrt(total).tolist(),single_mark=T.tolist(),
        root_dual=diag.tolist(),ratio_relative_to_4=f.tolist(),
        fixed_transfer_extrapolation=(f*scale[0]).tolist())
    print(json.dumps(row,indent=1))
    return row
if __name__=='__main__':
    data=run()
    if '--store'in sys.argv:output('diagonal',data)
    else:
        old=json.loads((home/'diagonal.json').read_bytes())
        assert data.keys()==old.keys()
        for k,v in data.items():
            if isinstance(v,list):np.testing.assert_allclose(v,old[k],rtol=2e-10,atol=1e-14)
            else:assert v==old[k]
