"""Extract lag Gram factors for the low branch without rebuilding the D3 transfer."""
from grid3 import *
from importlib.util import spec_from_file_location,module_from_spec
spec=spec_from_file_location("highlow_lag",stage/'price.py')
ll=module_from_spec(spec)
spec.loader.exec_module(ll)
def latest(E,N,ids,V,api,ops):
    k=z0(E)
    tag,Y=shift5(api,ops,(k,),decode(ids),V)
    n,_,w=metrics(tag,k)
    G=defaultdict(list)
    for r in range(1,6):
        use=n==r
        J=Y[use]
        G[r].append((J.T@(J*w[use,None])).tolist())
    for (n,r),M in direct_terms(E,ids,V).items():G[n+r-1].append(M.tolist())
    return dict(G)
def middle(E,A,N,H,V):
    ids,B=post_frame(E,A,H,V,N)
    J,n,lam,p=measure(A,ids)
    data={}
    for d in np.unique(n):
        use=n==d
        rates,inv=np.unique(lam[use],return_inverse=True)
        W=B[use]
        Z=np.stack([np.bincount(inv,weights=p[use]*r)for r in (W[:,:,None]*W[:,None,:]).reshape(len(W),9).T],axis=1)
        data[int(d)]=dict(rates=rates.tolist(),gram=Z.reshape(-1,3,3).tolist())
    return data
def build():
    N=Time(18)
    tab=spans_array((),raw())
    out={}
    with native()as api:
        for E in selected():
            ids,W=ll.merged(E)
            V=N.integrate(ids,W)
            del W
            print(code(E),'input',len(V),flush=True)
            a=latest(E,N,ids,V,api,tab)
            b={}
            for A in intermediate(E):
                b[code(A)]=middle(E,A,N,digest(ids,5),V)
                print(code(E),code(A),flush=True)
            out[code(E)]=dict(latest=a,middle=b)
            del V
    return out
if __name__=='__main__':
    data=build();p=root3/'lower.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(data,g,separators=(',',':'));g.write('\n')
    else:
        old=read(p)
        for k,r in data.items():
            for n,A in r['latest'].items():np.testing.assert_allclose(A,old[k]['latest'][str(n)],rtol=1.e-7,atol=1.e-23)
            for a,b in r['middle'].items():
                for n,A in b.items():np.testing.assert_allclose(A['gram'],old[k]['middle'][a][str(n)]['gram'],rtol=1.e-7,atol=1.e-23)
