"""Emit rank six against a direct lag basis, preserving contact and momentum until the merge."""
from size import *
from lag import moments
import inspect,input5
@contextmanager
def library6():
    template=inspect.getsource(input5.native5).replace('def native5()', 'def tempbuilder()')
    old=(dest/'gather.h').read_text('utf8')
    header=old.replace('1<<20','1<<22').replace('>>44','>>42')
    assert old!=header
    template=template.replace("(dest/'gather.h').read_text('utf8')",'HEADER')
    env=dict(vars(input5),HEADER=header)
    exec(template,env)
    with env['tempbuilder']()as v:yield v
def temporal(g,V):
    cols=np.vstack(list(g.values()))
    rates=6*2.974+9*np.arange(1,55)
    L=np.asarray([np.concatenate([moments(*k,b,rates)for k in g],axis=-1)[:,:30]for b in range(1<<len(V))])
    v,q0=np.linalg.qr(cols.T,mode='reduced')
    left,D,right=np.linalg.svd(L.reshape(-1,len(cols))@q0.T,full_matrices=False)
    rank=12 if V else 18
    loss=np.linalg.norm(D[rank:])/np.linalg.norm(D)
    return np.ascontiguousarray(v@right[:rank].T),np.ascontiguousarray((left[:,:rank]*D[:rank]).reshape(*L.shape[:3],rank)),loss
def each(api,E,i,V,g,ops):
    root=base/code(E)
    info=json.loads(paths(E)[1].read_bytes())
    args=mark_args(E,i,ops)
    assert list(args[0])==[idx[k]for k in V]
    assert all(tuple(a for j,(a,t)in enumerate(e)if j!=l)==V for p,e,l in g)
    D,L,loss=temporal(g,V)
    cap=2800000 if V else 1800000
    X=np.zeros((cap,D.shape[1]))
    tags=np.empty(cap,np.uint64)
    api.open_table(X.shape[1],cap,tags.ctypes.data,X.ctypes.data)
    length=0
    for j in range(info['parts']):
        t=np.fromfile(root/(str(j)+'.raw'),dtype=rawrow)
        names=t['i']>>20
        first=np.r_[0,np.flatnonzero(names[1:]!=names[:-1])+1]
        src,unit=scaled(E,names[first],np.ones(len(first)))
        A=csr_matrix((t['v'],t['i']%2**20,np.r_[first,len(t)]),shape=(len(first),len(D)))
        val=np.ascontiguousarray((A@D)*unit[:,None])
        length+=len(first)
        del t,names,first,A,unit
        n=api.mark(len(src),6,len(V),len(args[1]),cap,*(v.ctypes.data for v in (*args,src,val)))
        assert n>=0,n
        del src,val
    assert length==sum(info['words'])
    print(code(E),length,n,api.stat_table(),loss,flush=True)
    return dict(key=tags[:n],data=X[:n],L=L,loss=loss,events=int(api.stat_table()))
def stage(w,select=()):
    ops=raw()
    with library6()as api:
        for E,i,V,g in branches():
            if select and code(E)not in select:continue
            p=w/(code(E)+'_compressed.npz')
            if p.exists():continue
            data=each(api,E,i,V,g,ops)
            with p.open('xb')as stream:np.savez(stream,**data)
            del data
if __name__=='__main__':
    w=Path(sys.argv[1])if len(sys.argv)>1 else Path(tempfile.mkdtemp(prefix='tirg-onepair-'))
    print(w,flush=True)
    stage(w,sys.argv[2:])
