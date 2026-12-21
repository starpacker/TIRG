"""Common first three and fourth chaos before the true propagation; rank 6 by 3+3 Gram."""
from sixgram import *
def through5(api,t,H,E):
    # Small output rank. All lower degrees remain signed until the final aggregation.
    k,states,val=t
    group=sym[list(f.stab(E))]
    buf=np.zeros(len(H),hdtype)
    for n,w in enumerate(H):
        buf[n]['n']=len(w)
        buf[n]['h'][:len(w)]=w
    out=np.empty(1450000,dtype=rawrow)
    args=(np.empty(0,np.uint8),group,f.ix.astype(np.int32),iv,k,states,val)
    mats=[];p=0;step=320
    while p<len(H):
        rows=buf[p:p+step]
        m=api(len(rows),5,0,len(group),len(out),*(v.ctypes.data for v in (*args,rows,out)))
        if m==-1:
            assert step>1
            step//=2
            continue
        assert m>=0,m
        keys=out['i'][:m]
        assert not (keys%4).any()
        rows0=keys>>44;names=(keys%(2**44))>>2
        mats.append((names.astype(np.uint64),rows0.astype(np.int32)+p,out['v'][:m].copy()))
        p+=len(rows)
    a,b,c=(np.concatenate(v)for v in zip(*mats))
    del mats
    ids,sel=np.unique(a,return_inverse=True)
    del a
    M=coo_matrix((c,(sel,b)),shape=(len(ids),len(H))).tocsr()
    return ids,M
def waves(E,l,previous):
    H,W=kernels(E,l)
    low={};tags=[];offset={}
    for t,U in W.items():
        if len(t)==1:
            W[t]=U[:,1:]
            s=previous[t]
            low[t]={k:v[1:]for k,v in s.items()}
        else:low[t]=previous[t.replace('-','/')]
        tags.append(t)
    K=sorted({h for g in low.values()for h in g})
    values=[]
    for t in tags:
        a=sum(v.shape[1] for v in values)
        V=np.array([low[t].get(h,[0.]*W[t].shape[1])for h in K])
        values.append(np.vstack([W[t],V]))
        offset[t]=slice(a,a+W[t].shape[1])
    return H,[tuple(bytes.fromhex(k))for k in K],np.hstack(values),offset
def powers(E,R,d,weight,K,t):
    # The norm of each weighted field. Retain the full creation tree of n<=5.
    N=len(t)
    num=defaultdict(list)
    for gone in subsets(N):
        beta=np.ones(len(R));occupied=defaultdict(int)
        for a,j in enumerate(t):
            b=122-j if a in gone else j
            beta*=np.maximum(0,(R==b).sum(axis=1)+occupied[b]+(0 if a in gone else 1))
            occupied[b]+=-1 if a in gone else 1
        group=weight*beta
        for n in range(1,6):num[n+N-2*len(gone)].append(np.sqrt((group*(d==n))@K))
    return {k:sum(v)**2 for k,v in num.items() if k>=0}
def lifted(E,L,res):
    H,K,V,sp=waves(E,L,res)
    print('basis',code(E),len(H),len(K),V.shape,flush=True)
    X=V[:len(H)]
    if not X.any():return H,K,V,sp,None
    S=Splits(E,H)
    n6,q6=S.gram(X)
    up=None
    if len(E)>1:
        b=iv.copy()
        for j in set(idx[v] for v in E):b[[j,122-j]]*=2
        up,_=S.gram(X,b)
        assert np.max(n6-up)<1e-8
    return H,K,V,sp,(n6,q6,up)
def for_key(api,ops,E,L,res):
    H,K,V,sp,g=lifted(E,L,res)
    if g is None:return {}
    n6,q6,up=g
    print('degree6',code(E),n6.sum(),q6.sum(axis=1),flush=True)
    ids,M=through5(api,ops,H+K,E)
    n,lam,w=metrics(ids,E[0],E[1:])
    R=digest(ids,6)
    print('edges',code(E),M.shape,M.nnz,flush=True)
    data={}
    for t,col in sp.items():
        Z=V[:,col]
        Y=(M@Z)**2
        G=np.zeros((7,Z.shape[1]))
        for j in range(1,6):G[j]=(w*(n==j))@Y
        v=G[6]=n6[col]
        if len(t)==1:
            data[t]=dict(kernel=G.tolist(),parts=q6[:,col].tolist(),charge=charge(G,E[0]))
            continue
        shape=key(t.replace('-','/'))
        i,s,k=shape
        raw={'':np.sqrt(G.sum(axis=0)).tolist()}
        for take in subsets(len(s))[1:]:
            pic=tuple(idx[s[j][0]]for j in take)
            den=prod(iv[b] for b in pic)
            norms=powers(E,R,n,w,Y,pic)
            a,c=(1.,1.) if len(pic)==1 else (1.,2.5) if pic[0]!=pic[1] else (2.,4.5)
            tail=c*np.maximum(0.,up[col]-v)
            mixed=norms.get(4+len(pic),0.)+norms.get(2+len(pic),0.)*(len(pic)==2)
            scaled=sum(norms.values())+a*v+tail+2*np.sqrt(tail*mixed)
            raw[''.join(map(str,take))]=np.sqrt(scaled*den).tolist()
        r=scalar(shape,G)
        a=cost(t.replace('-','/'),raw,G)
        data[t]=dict(kernel=G.tolist(),parts=q6[:,col].tolist(),charge=[min(r[0],a),*r[1:]],
                     plain=r[0],raw=raw,up=up[col].tolist())
    return data
def collect4(select):
    prev=json.loads((here/'signed3.json').read_bytes())
    rem=base/'rem3.json'
    prev.update(json.loads(rem.read_bytes())if rem.exists()else regenerate())
    ops=spans_array((),raw())
    with native()as api:
        for E,L in consume():
            if select and code(E)not in select:continue
            path=work/(code(E)+'_grams.json')
            if path.exists():continue
            d=for_key(api,ops,E,L,prev)
            with path.open('x')as g:json.dump(d,g)
            print('done',code(E),len(d),flush=True)
def digest4():
    rows={}
    for E,L in consume():
        path=work/(code(E)+'_grams.json')
        if not path.exists():continue
        groups=json.loads(path.read_bytes())
        for k,t in groups.items():rows[k]=t
    y={k:v['charge']for k,v in rows.items()}
    w=aggregate(y,lambda t:True)
    units={n:aggregate(y,lambda t:len(t.split('-')[0])==2*n+1)for n in [0,1,2]}
    return dict(complete=w,unread=units,rows=rows)
if __name__=='__main__':
    if '--fast'not in sys.argv:collect4([v for v in sys.argv[1:]if not v.startswith('-')])
    report=digest4()
    print(report['complete'],{k:x['total']for k,x in report['unread'].items()})
