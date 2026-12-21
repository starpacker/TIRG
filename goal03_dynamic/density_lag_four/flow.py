"""Extend the signed first- and second-cut time kernels by one output degree."""
from pathlib import Path
import sys
top=Path(__file__).resolve().parent
sys.path.insert(0,str(top.parent/'density_lag_sum'))
from moved import *
work=base/'lag4'
def filename(e):return work/(code(e)+'.npz')
def reduce_time(api,X,args,src,sinks):
    # Contract sparse signed transfer rows with the temporal samples and
    # discard all other degrees before aggregating the output orbits.
    buf=np.empty(900000,dtype=emitrow)
    n=0;step=12000;hits=Counter()
    while n<len(src):
        r=src[n:n+step]
        vals=X[n:n+step]
        for k,p in args.items():
            t=api(len(r),4,len(p[0]),len(p[1]),len(buf),*(v.ctypes.data for v in (*p,r,buf)))
            if t==-1:
                # New recursive call only for this target subgroup.
                cut=len(r)//2
                assert cut>0
                for sl in (slice(None,cut),slice(cut,None)):
                    hits+=reduce_time(api,vals[sl],{k:p},r[sl],sinks)
                continue
            assert t>=0
            subset=buf[:t]
            subset=subset[subset['id']>=4*128**3]
            if not len(subset):continue
            keys,idx0=np.unique(subset['id'],return_inverse=True)
            A=coo_matrix((subset['v'],(idx0,subset['row'])),shape=(len(keys),len(r))).tocsr()
            data=A@vals
            hits[k]+=len(subset)
            dst=sinks[k]
            for j,row in zip(keys,data):
                if j in dst:dst[j]+=row
                else:dst[j]=row.copy()
        n+=len(r)
    return hits
def terms(api,ops,E,src,N):
    root=base/code(E)
    info=json.loads(paths(E)[1].read_bytes())
    vals=[(c,m,tuple(r))for c,m,r in json.loads((root/'vals.json').read_bytes())]
    T0,nu=assign(E,src,vals,N)
    by=defaultdict(lambda:np.zeros_like(next(iter(T0.values()))))
    for (t,p,early),a in T0.items():by[p,early]+=a
    W=np.vstack(list(by.values())).T.copy()
    del T0
    args={}
    for n in range(1,len(E)+1):
        for r in sorted(set(combinations(E,n))):
            a=list(E)
            for i in r:a.remove(i)
            args[r]=(np.array([idx[k]for k in a],np.uint8),sym[list(f.stab(r))],f.ix.astype(np.int32),iv,*spans_array(a,ops))
    hits=Counter();sink=defaultdict(dict)
    for j in range(info['parts']):
        data=np.fromfile(root/(str(j)+'.raw'),dtype=rawrow)
        word=data['i']>>20
        starts=np.r_[0,np.flatnonzero(word[1:]!=word[:-1])+1]
        w,units=scaled(E,word[starts],np.ones(len(starts)))
        H=csr_matrix((data['v'],data['i']%2**20,np.r_[starts,len(word)]),shape=(len(starts),len(vals)))
        del data,word
        for a in range(0,len(starts),20000):
            u=slice(a,a+20000)
            X=(H[u]@W)*units[u,None]
            hits+=reduce_time(api,X,args,w[u],sink)
        del X,w,H
    print('d4',code(E),[(code(k),len(sink[k]),hits[k])for k in args],flush=True)
    eye=np.eye(len(by)*N.n)
    T={(None,p,early):eye[j*N.n:(j+1)*N.n]for j,(p,early)in enumerate(by)}
    return T,sink
def dump(api,ops,E,src,N):
    T,S=terms(api,ops,E,src,N)
    out={}
    for k in list(S):
        d=S.pop(k)
        M=np.stack(list(d.values()));ids=np.array(list(d))
        del d
        data=defaultdict(lambda:np.zeros(41))
        if len(k)==1:
            integrated(T,N,k[0],ids,M,4,data)
            out[code(k)+'_keys']=np.asarray(list(data),np.uint8)
            out[code(k)+'_values']=np.stack(list(data.values()))
        else:
            stream=defaultdict(lambda:defaultdict(lambda:np.zeros(10)))
            project(N,T,{k:(ids,M)},stream)
            for j,vals in stream.items():
                name=f.shape_name(*j).replace('/','-')
                out[name+'_keys']=np.asarray(list(vals),np.uint8)
                out[name+'_values']=np.stack(list(vals.values()))
        del M
    with filename(E).open('xb')as stream:np.savez(stream,**out)
    print('saved',code(E),sum(b.nbytes for b in out.values()),flush=True)
def stages(selected=()):
    N=f.Nodes(10)
    work.mkdir(exist_ok=True)
    ops=raw()
    with native()as api:
        for E,src in sorted(groups().items(),key=lambda u:-len(u[0])):
            if selected and code(E)not in selected:continue
            if not filename(E).exists():dump(api,ops,E,src,N)
if __name__=='__main__':stages(sys.argv[1:])
