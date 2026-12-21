"""Floating signed stationary trial on all 0..4 slots. Never a density truncation certificate."""
from cache_end import *
@contextmanager
def library(fifth=False,sixth=False):
    with tempfile.TemporaryDirectory(prefix='tirg-close-')as work:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        lib=Path(work)/('close.dll'if os.name=='nt'else'close.so')
        if fifth:cc+=['-DONLY_FIFTH']
        if sixth:cc+=['-DONLY_SIXTH']
        subprocess.run(cc+['-O3','-shared','-fPIC',str(home/'close.c'),'-o',str(lib)],cwd=work,check=True)
        api=ct.CDLL(str(lib))
        api.apply.argtypes=[ct.c_int]*2+[ct.c_void_p]*11
        api.apply.restype=ct.c_longlong
        try:yield api if sixth else api.apply
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def word(A):
    c=0
    for a in A:c=128*c+1+int(a)
    return c
def trial(orbit=None):
    g=np.zeros(128**3)
    gs=json.loads((home.parent/'density_adjoint4/g.json').read_bytes())
    assert gs[0]==['',1.,1.] and len(gs)==848
    for n,(y,c,w)in enumerate(gs[1:],1):
        H=tuple(bytes.fromhex(y))
        assert np.all(f.ix[list(H)].sum(axis=0)==0)
        a=w*prod(iv[j]for j in H)
        for key in {word(canon(image[list(H)])[:-1])for image in sym}:
            assert not g[key]
            g[key]=a
            if orbit is not None:orbit[key]=n
    return g
def spans(E,ops):
    B,v,r,span=ops
    terms=[];weights=[]
    ind=np.zeros((128**3,2),np.int32)
    e=Counter(122-idx[k]for k in E)
    grade={}
    for P,(a,b)in span.items():
        if len(P)>3:continue
        rows=[]
        for i in range(a,b):
            V=tuple(B[i,1:1+B[i,0]])
            if V not in grade:grade[V]=3+len(V)-2*sum((e&Counter(V)).values())
            rows.append((grade[V],i))
        ind[word(P)]=(len(terms),len(terms)+len(rows))
        for z0,i in sorted(rows):
            terms.append([*B[i,:4],z0])
            weights.append(v[i])
    return ind,np.asarray(terms,np.uint8),np.asarray(weights)
def spans_array(E,ops):
    B,v,r,span=ops
    ix=np.full(len(B),-1,np.int32)
    for P,(a,b)in span.items():
        if len(P)<=3:ix[a:b]=word(P)
    rank=3+B[:,0].astype(int)
    valid=np.arange(3)[None,:]<B[:,0,None]
    for j,n in Counter(122-idx[k]for k in E).items():
        rank-=2*np.minimum(n,((B[:,1:4]==j)&valid).sum(axis=1))
    sel=np.flatnonzero(ix>=0)
    order=sel[np.argsort(ix[sel]*8+rank[sel],kind='stable')]
    keys=ix[order]
    off=np.r_[0,np.flatnonzero(keys[1:]!=keys[:-1])+1,len(keys)]
    ind=np.zeros((128**3,2),np.int32)
    ind[keys[off[:-1]]]=np.stack((off[:-1],off[1:]),axis=1)
    st=B[order].copy()
    st[:,-1]=rank[order]
    return ind,st,v[order]
def contract(apply,E,g,ops,src,orbit=None,low=None):
    arr=[np.array([idx[k]for k in E],np.uint8),g,iv,f.ix.astype(np.int32),*spans_array(E,ops),src]
    assert all(v.flags.c_contiguous for v in arr)
    tot=np.zeros((8,5),float)
    costs=0
    for p in range(0,len(src),80000):
        t=np.zeros_like(tot)
        batch=src[p:p+80000]
        y=np.zeros(848 if low is None else len(low))
        k=apply(len(batch),len(E),*(v.ctypes.data for v in arr[:-1]),batch.ctypes.data,t.ctypes.data,
                None if orbit is None else orbit.ctypes.data,y.ctypes.data)
        assert k>=0
        tot+=t
        if low is not None:low+=y
        costs+=k
    return tot,costs
def run_close(select,record=None):
    costs={};out={}
    orbit=np.zeros(128**3,np.int32)
    G=trial(orbit)
    old=json.loads((home/'profile.json').read_bytes())['groups']
    ops=raw()
    with library()as api:
        for E in sorted(groups(),key=len):
            k=code(E)
            if select and k not in select:continue
            dest,note=paths(E)
            info=json.loads(note.read_bytes())
            assert sum(info['words'])==sum(old[k]['words'])
            src=np.fromfile(dest,hdtype)
            assert sha256(src.tobytes()).hexdigest()==info['sha256']
            low=np.zeros(848)
            a,b=contract(api,E,G,ops,src,orbit,low)
            if record is not None:record[k]=low
            w=a.sum(axis=0)
            print(k,'cost',b,'0..4',w,'sum',w.sum(),flush=True)
            assert abs(w[0]-old[k]['gaussian_projection'])<1e-7
            costs[k]=b
            out[k]=dict(negative2=info['negative2'],norm2=info['sq'],trial=a.tolist())
    m=sum(np.array(v['trial'])for v in out.values())
    print('total',m.sum(axis=0),'all',m.sum(),flush=True)
    return dict(groups=out,degrees=m.sum(axis=0).tolist(),total=float(m.sum()))
if __name__=='__main__':
    select=[a for a in sys.argv[1:]if not a.startswith('-')]
    ans=run_close(select)
    if not select:
        dest=home/'trial.json'
        if '--store'in sys.argv:
            with dest.open('x',encoding='ascii')as g:json.dump(ans,g,indent=1);g.write('\n')
        else:
            data=json.loads(dest.read_bytes())
            for k,row in data['groups'].items():
                for col,v in row.items():
                    np.testing.assert_allclose(v,ans['groups'][k][col],rtol=3e-9,atol=3e-10)
