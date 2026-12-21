"""Keep the actual time kernels and all frequencies in the D4 rank 6..8 screen."""
from pair import *
sys.path.insert(0,str(pairhome.parent/'density_reflect_high'))
import lag_cost as lc
def family(A):
    for E in groups():
        if A not in set(combinations(E,2)):continue
        if len(E)>2 and code(A)not in ('da','dd'):continue
        yield E
def weights2(E,A,N):
    V=list(E)
    for i in A:V.remove(i)
    tags=np.array([(n,j)for n in range(6,9)for j in range(1,n*9+1)])
    rates=tags[:,0]*2.974+9*tags[:,1]
    B,times,err=before(E,A,N)
    d=defaultdict(lambda:np.zeros((1<<len(V),len(tags),10,B.shape[1])))
    for mask in range(1<<len(V)):
        for (p,early),T in times.items():
            for act,cross,k,y in each(early,p):
                if tuple(b for b,t in act)!=A:continue
                W=weight(N,rates,mask,p,act,cross,k,y)@T
                for j,(i,t)in enumerate(act):
                    if y is not None and t>y:continue
                    labels=tuple((b,0 if y is None else max(0,r-y))for b,r in act[:j]+act[j+1:])
                    d[f.shape_name(i,labels,k)][mask]+=W
    labels=sorted(d)
    Z=np.concatenate([d[j]for j in labels],axis=2)
    Q,R=np.linalg.qr(B,mode='reduced')
    Z=Z@R.T
    u,s,v=np.linalg.svd(Z.reshape(-1,len(R)),full_matrices=False)
    rank=min(int((s>s[0]*1e-12).sum())+1,len(R))
    T=(u[:,:rank]*s[:rank]).reshape(*Z.shape[:-1],rank)
    D=np.ascontiguousarray(Q@v[:rank].T)
    res=float(np.linalg.norm(s[rank:])/np.linalg.norm(s))
    return dict(tags=tags,V=np.array([idx[j] for j in V]),L=T,S=s,labels=labels,
           err=err,res=res),D
def cache_grams(api,E,A,path):
    z,D=weights2(E,A,f.Nodes(10))
    r=D.shape[1]
    print(paircode(E,A),r,z['res'],flush=True,file=sys.stderr)
    cap=45000
    keys=np.zeros(cap,'i8');G=np.zeros((cap,r,r))
    labels=list(z['V'])+[-1]*(2-len(z['V']))
    codes=(f.ix.astype('i4')@np.array([1,13,169],'i4')).astype('i4')
    kin=((q-2974)//9000).astype('i4')
    assert not api.start(r,cap,codes.ctypes.data,kin.ctypes.data,*labels,keys.ctypes.data,G.ctypes.data)
    info=json.loads(paths(E)[1].read_bytes())
    for j in range(info['parts']):
        data=np.fromfile(base/code(E)/(str(j)+'.raw'),dtype=rawrow)
        word=data['i']>>20
        starts=np.r_[0,np.flatnonzero(word[1:]!=word[:-1])+1]
        w,_=scaled(E,word[starts],np.ones(len(starts)))
        P=csr_matrix((data['v'],data['i']%2**20,np.r_[starts,len(word)]),shape=(len(starts),len(D)))
        x=np.ascontiguousarray(P@D)
        n=api.addwords(w.ctypes.data,x.ctypes.data,len(w),len(z['V']))
        assert n>0,n
    api.stopraw()
    with path.open('xb')as h:np.savez(h,K=keys[1:n],G=G[1:n],i=-1,**z)
def branch(api,A,dest,op):
    norms={}
    refs={}
    for E in family(A):
        tag=paircode(E,A)
        p=dest/('upper_'+tag+'.npz')
        if not p.exists():cache_grams(api,E,A,p)
        wit=np.load(p)
        x=lc.channels(p)
        u=list(wit['labels'])
        refs[tag]=dict(err=float(wit['err']),truncated=float(wit['res']),columns=wit['G'].shape[-1],rows=len(wit['K']),
                 terms={str(k):float(np.linalg.norm(v,axis=0).reshape(-1,10).sum(axis=0)@f.Nodes(10).w)for k,v in x.items()})
        if not norms:
            labels=u
            norms={m:np.zeros((m*9,10*len(labels)))for m in range(6,9)}
        assert u==labels
        for (m,*_),y in x.items():norms[m]+=y
    X=np.zeros((10,len(labels)*10))
    for k,t in norms.items():X[k]=np.linalg.norm(t,axis=0)
    Y=op@X
    row={}
    for j,lbl in enumerate(labels):
        row[str(lbl)]=direct(*key(str(lbl)),Y[:,10*j:10*j+10]**2).tolist()
    fee=aggregate(row,lambda _:True)
    print(code(A),fee['total'],file=sys.stderr,flush=True)
    return dict(refs=refs,pre=X[6:9].tolist(),rows=row,total=fee)
def run(dest):
    rate=lc.dynamic()
    with lc.binary()as api:
        data={code(A):branch(api,A,dest,rate)for A in groups()if len(A)==2}
    return dict(data=data,matrix=rate.tolist(),overall=aggregate({t:v for j in data.values()for t,v in j['rows'].items()},lambda _:True))
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1])),indent=1))
