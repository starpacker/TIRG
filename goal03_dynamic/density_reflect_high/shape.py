"""L2 control of simultaneous last-vertex tests by directional occupancies."""
from moments import *
def simplex(V,steps=8):
    # Weighted combination of rank-one ellipsoids. V shape t x admissible x r.
    if V.shape[1]==1:return np.sum(V[:,0,:]**2,axis=1)
    w=np.full(V.shape[:2],1./V.shape[1])
    best=np.full(V.shape[0],np.inf)
    for _ in range(steps):
        eig,U=np.linalg.eigh(V.transpose(0,2,1)@(V*w[:,:,None]))
        sq=np.sqrt(np.maximum(eig,np.maximum(eig[:,-1:],1.e-200)*1e-14))
        scale=(((V@U)**2)/sq[:,None,:]).sum(axis=2)
        mx=scale.max(axis=1)
        best=np.minimum(best,sq.sum(axis=1)*mx)
        w*=np.power(scale/np.maximum(mx[:,None],1e-220),3)
        w+=1.e-10;w/=w.sum(axis=1,keepdims=True)
    return best
def projected(A,tags,L,s):
    rk=len(L[0,0])
    result=np.zeros((8,8,30))
    parity=(1 if s=='a'else 0)
    for u,(m,b)in enumerate(branch):
        time=L[tags[:,0]==m]
        for k,mat in enumerate(A[u]):
            if not mat.any():continue
            K=np.arange(max(1,k),min(9*m,k+9*b)+1)
            K=K[K%2==parity]
            if not len(K):continue
            trial=time[K-1].transpose(1,0,2)
            col=mat.transpose(2,0,1)
            eig,O=np.linalg.eigh(col)
            root=O*np.sqrt(np.maximum(0,eig))[:,None,:]
            V=(trial[None,:,:,:]@root[:,None,:,:]).reshape(8*30,len(K),rk)
            result[u]+=simplex(V).reshape(8,30)
    return np.sqrt(result)
def archive(work,tag):
    src=np.load(work/(tag+'_angular.npz'))
    X=src['A'];flags=src['phi'].max(axis=0)
    totals=projected(X,src['tags'],src['L'],tag)
    return totals,flags
def price_levels(data,hi,symbol):
    op=np.array(json.loads((folder/'scale.json').read_bytes())['op'])
    pre=np.load(folder/'pre.npz')
    y=json.loads((folder/'signed.json').read_bytes())[symbol]
    tiny=json.loads((folder/'pre.json').read_bytes())[symbol]
    small={}
    for m in range(6,10):
        if m<8:small[m]=np.linalg.norm(np.array(y['envelope'][str(m)]),axis=0)
        else:small[m]=np.linalg.norm(pre[symbol+str(m)],axis=0)
    # Each angular index aggregates the two contributions to b2 and the final direct b1 stream.
    price=np.zeros((4,8,30))
    for j,(m,b)in enumerate(branch):price[m-6]+=data[j]
    # The tiny constant and linear terms remain as ordinal input. Pay their integrated sup
    # with a guaranteed per-node dominating norm, using the positive Gauss weights.
    for m,h,A,B in [(6,7,1,0),(6,6,1,1),(7,7,1,1)]:
        val=tiny['terms'][str((m,h,A,B,0))]
        price[m-6]+=val/np.min(f.Nodes(10).w)*np.sqrt(hi[:,None])
    raw=np.zeros_like(price)
    direct=np.zeros((10,30))
    rest=np.zeros_like(direct)
    for m in range(6,10):
        u=small[m]
        raw[m-6]=u*np.sqrt(hi[:,None])
        direct[m]=u
        wait=('ac','dac')if symbol=='a'else('dc','ddc')
        rest[m]=np.linalg.norm(sum(pre[s+str(m)]for s in wait),axis=0)
    lower=np.minimum(price,raw)
    rnew=np.zeros((12,10,30))
    matrix=op.copy()
    for j,(a,b)in enumerate(hooks[:-1]):
        for m in range(6,10):
            k=m-a+b
            c=sqrt(factorial(m)*factorial(k))/factorial(m-a)
            matrix[k,m]-=c*sqrt(hi[j])
            rnew[k,m]+=c*lower[m-6,j]
    assert matrix[:,6:].min()>-1e-10
    rnew+=np.maximum(matrix,0)[:,:,None]*direct[None,:,:]
    radd=op[:,:,None]*rest[None,:,:]
    compare=(norm(lower.reshape(-1,30))/np.maximum(norm(raw.reshape(-1,30)),1e-60)).reshape(4,8)
    return dict(ratio=compare.tolist(),singlet=rnew[:,6:].tolist(),others=radd[:,6:].tolist())
def price_all(tab):
    out={}
    for group in ['singlet','others','joint','six','seven','eight','nine']:
        d={}
        for s in ('a','d'):
            v,w=[np.array(tab[s][h])for h in ('singlet','others')]
            if group in ('six','seven','eight','nine'):
                d[s]=(v+w)[:,['six','seven','eight','nine'].index(group)]
            else:d[s]=((group!='others')*v+(group!='singlet')*w).sum(axis=1)
        out[group]=bill(d)
        print(group,out[group]['total'],flush=True)
    return out
def run(work):
    terms={}
    for s in ('a','d'):
        data,hi=archive(work,s)
        terms[s]=price_levels(data,hi,s)
        print(s,np.array(terms[s]['ratio']),flush=True)
    return dict(terms=terms,budgets=price_all(terms),fields=hooks,raw_max=hi.tolist())
if __name__=='__main__':
    p=folder/'shape.json'
    if len(sys.argv)>1:
        t=run(Path(sys.argv[1]))
        if '--store'in sys.argv:
            with p.open('x',encoding='ascii')as g:json.dump(t,g,separators=(',',':'));g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        prices=price_all(old['terms'])
        for g,d in prices.items():np.testing.assert_allclose(d['matrix'],old['budgets'][g]['matrix'],rtol=1e-9)
