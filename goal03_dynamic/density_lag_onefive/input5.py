"""Exactly retain all third-vertex fifth-chaos outputs and every contact on the ten-node time grid."""
from pathlib import Path
import sys
dest=Path(__file__).resolve().parent
sys.path.insert(0,str(dest.parent/'density_reflect_high'))
from lag import *
@contextmanager
def native5():
    s=(dest.parent/'density_lag_sum/mark.c').read_text('utf8')
    s=s.replace('static int emit(',(dest/'gather.h').read_text('utf8')+'\nstatic int emit(')
    s=s.replace('if(n-r>top)return 1;', 'if(n-r>top||n+r<top||((n-r-top)&1))return 1;')
    s=s.replace('if((!n&&top<=4)||n>6||size>=cap)return 0;','if(n!=top)return 0;')
    a=s.index('        if(top<=4)target')
    b=s.index('    }\n    int b=E',a)
    s=s[:a]+'        return receive(4*best+mask,x);\n'+s[b:]
    s=s.replace('target=out;size=0;','bnd=(const double*)out;')
    with tempfile.TemporaryDirectory(prefix='tirg-one5-')as workdir:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        dll=Path(workdir)/('act.dll'if os.name=='nt'else'act.so')
        file=Path(workdir)/'mark5.c';file.write_bytes(s.encode('utf8'))
        subprocess.run(cc+['-O3','-shared','-fPIC',str(file),'-o',str(dll)],cwd=workdir,check=True)
        api=ct.CDLL(str(dll))
        api.mark.argtypes=[ct.c_int]*5+[ct.c_void_p]*9
        api.open_table.argtypes=[ct.c_int]*2+[ct.c_void_p]*2
        api.stat_table.restype=ct.c_uint64
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def one(api,E,i,V,g,ops,d):
    root=base/code(E)
    info=json.loads(paths(E)[1].read_bytes())
    args=mark_args(E,i,ops)
    assert list(args[0])==[idx[k]for k in V]
    assert all(tuple(a for j,(a,t)in enumerate(e)if j!=l)==V for p,e,l in g)
    n=0
    cap=460000
    cols=np.ascontiguousarray(np.concatenate(list(g.values()),axis=0).T)
    X=np.zeros((cap,cols.shape[1]))
    labels=np.empty(cap,np.uint64)
    api.open_table(X.shape[1],cap,labels.ctypes.data,X.ctypes.data)
    length=0
    for j in range(info['parts']):
        t=np.fromfile(root/(str(j)+'.raw'),dtype=rawrow)
        names=t['i']>>20
        first=np.r_[0,np.flatnonzero(names[1:]!=names[:-1])+1]
        src,unit=scaled(E,names[first],np.ones(len(first)))
        A=csr_matrix((t['v'],t['i']%2**20,np.r_[first,len(t)]),shape=(len(first),len(cols)))
        val=np.ascontiguousarray((A@cols)*unit[:,None])
        n=api.mark(len(first),d,len(V),len(args[1]),cap,*(v.ctypes.data for v in (*args,src,val)))
        assert n>=0,n
        length+=len(first)
        del t,names,first,src,A,val
    assert length==sum(info['words'])
    print(code(E),d,length,n,api.stat_table(),flush=True)
    labels=labels[:n]
    names,pos=np.unique(labels>>2,return_inverse=True)
    deg,rate,w=metrics(names,i)
    assert (deg==d).all()
    kinetic=np.rint((rate-d*2.974)/9).astype(int)
    assert np.all((kinetic>0)&(kinetic<=9*d))
    Y=np.zeros((len(names),30))
    for mask in range(1<<len(V)):
        select=np.flatnonzero(labels%4==mask)
        if not len(select):continue
        phi=np.arange(1,9*d+1)*9+d*2.974
        Z=np.concatenate([moments(*t,mask,phi)for t in g],axis=-1)
        assert np.max(abs(Z[:,30:]))<1e-16
        for K0 in range(1,len(phi)+1):
            rows=select[kinetic[pos[select]]==K0]
            if len(rows):Y[pos[rows]]+=X[rows]@Z[K0-1,:30].T
    return names,Y,int(api.stat_table())
def merged(w,s,d=5,select=()):
    ops=raw();out=[];info={}
    with native5()as api:
        for E,i,V,g in branches():
            if code((i,))!=s or (select and code(E)not in select):continue
            ids,T,n=one(api,E,i,V,g,ops,d)
            info[code(E)]=dict(rows=len(ids),emitted=n)
            out.append((ids,T))
    names=np.unique(np.concatenate([t[0]for t in out]))
    T=np.zeros((len(names),30))
    for ids,x in out:T[np.searchsorted(names,ids)]+=x
    i=f.root['acd'.index(s)]
    deg,rate,v=metrics(names,i)
    r=np.sqrt(v@(T*T))
    norm=float(np.sum(r.reshape(3,10)@f.Nodes(10).w))
    print('joint',s,len(names),norm,flush=True)
    if d==4 and not select:
        H,G=kernels((i,),[s])
        idxs=encode(np.asarray(H,np.uint64))
        old=G[s][:,1:31]
        sort=np.argsort(idxs)
        assert np.array_equal(names,idxs[sort])
        np.testing.assert_allclose(T,old[sort],rtol=1e-7,atol=1e-8)
        print('verified',s,np.max(abs(T-old[sort])),flush=True)
    path=w/(s+str(d)+'.npz')
    with path.open('xb')as stream:
        np.savez(stream,ids=names,T=T,norm=norm,meta=json.dumps(info))
    return norm
if __name__=='__main__':
    work=Path(sys.argv[1])if len(sys.argv)>1 else Path(tempfile.mkdtemp(prefix='tirg-onefive-'))
    print(work,flush=True)
    for s in (sys.argv[3:]or 'ad'):merged(work,s,int(sys.argv[2])if len(sys.argv)>2 else 5)
