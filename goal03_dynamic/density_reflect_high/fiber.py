"""Retain direction and sign over the dominant two annihilation channels at D3."""
from lag_cost import *
from itertools import combinations_with_replacement
@contextmanager
def library():
    with tempfile.TemporaryDirectory(prefix='tirg-fastlag-')as w:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        dest=Path(w)/('p.dll'if os.name=='nt'else'p.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(folder/'fiber.c'),'-o',str(dest)],cwd=w,check=True)
        api=ct.CDLL(str(dest))
        p=ct.c_void_p;j=ct.c_int
        api.init.argtypes=[p,p,p]
        api.evaluate.argtypes=[p,j,p,j,j,p,p,j,p,p]
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def shellmaps():
    bins={}
    table=np.full(170001,-1,'i4')
    table[85000]=0
    pairs=defaultdict(Counter)
    for x in range(123):
        for y in range(123):
            p=f.ix[x]+f.ix[y]
            r=tuple(sorted(map(abs,p)))
            j=bins.setdefault(r,len(bins))
            table[85000+int(p@[1,64,4096])]=j
            if tuple(p)==r:pairs[j][int(K[x]+K[y])]+=iv[x]*iv[y]
    assert len(bins)==len(pairs)
    return table,list(bins),pairs
def readbox(E,D):
    path,meta=paths(E);root=base/code(E)
    info=json.loads(meta.read_bytes())
    rawfile=np.memmap(path,dtype=hdtype,mode='r')
    assert sha256(rawfile).hexdigest()==info['sha256']
    V=np.empty((len(rawfile),D.shape[1]))
    j=0
    for t in range(info['parts']):
        x=np.fromfile(root/(str(t)+'.raw'),dtype=rawrow)
        w=x['i']>>20
        starts=np.r_[0,np.flatnonzero(w[1:]!=w[:-1])+1]
        mat=csr_matrix((x['v'],x['i']%2**20,np.r_[starts,len(x)]),shape=(len(starts),len(D)))
        V[j:j+len(starts)]=mat@D
        j+=len(starts)
    assert j==len(rawfile)
    return rawfile,V
def rawgram(E,i,U,api):
    root=idx[i]
    s=np.asarray(sym[list(f.stab(E))])
    assert 48%len(s)==0
    group=np.ascontiguousarray(np.tile(s,(48//len(s),1)))
    codes=(f.ix.astype('i4')@np.array([1,64,4096],'i4')).astype('i4')
    qs=(q//2).astype('i4')
    assert not api.init(*[v.ctypes.data for v in (codes,qs,group)])
    H,X=readbox(E,U)
    r=X.shape[1]
    table,items,pairs=shellmaps()
    G=np.zeros((3,len(items),64,2*r,2*r))
    stats=np.zeros(6,np.uint64)
    with tempfile.TemporaryDirectory(prefix='tirg-rhf-')as w:
        files=(ct.c_char_p*64)(*(os.fsencode(Path(w)/str(n))for n in range(64)))
        rc=api.evaluate(H.ctypes.data,len(H),X.ctypes.data,r,root,files,table.ctypes.data,len(items),G.ctypes.data,stats.ctypes.data)
        assert rc==0,rc
    print(code(E),r,stats,flush=True)
    return G,stats
def fold(tags,L,G):
    table,items,pairs=shellmaps()
    r=G.shape[-1]//2
    ans={m:np.zeros((3,9*m,30))for m in (6,7)}
    for m in (6,7):
        weights=L[0,tags[:,0]==m,:30,:r]
        for j,vec in enumerate(items):
            Kp=sum(int(z)**2 for z in vec)
            U=G[m-6,j]
            if Kp>9:assert not U[:,:r].any()
            for u,c in pairs[j].items():
                b=.09*(u-Kp)-.412
                V=U[:9*(m-2)+1]
                W=np.stack([V[:,:r,:r]*b*b,V[:,r:,r:],V[:,:r,:r]*b*b+V[:,r:,r:]+b*(V[:,:r,r:]+V[:,r:,:r])])
                start=0 if u else 1
                ks=np.arange(start,len(V))
                assert u or not V[0].any()
                M=weights[ks+u-1]
                ans[m][:,ks+u-1]+=c*np.einsum('ktl,aklj,ktj->akt',M,W[:,ks],M,optimize=True)
    weights=L[0,tags[:,0]==6,:30,:r]
    l=G[2,0,1:55,:r,:r]
    z=np.einsum('kti,kij,ktj->kt',weights,l,weights,optimize=True)
    return {k:np.sqrt(np.maximum(t,0))for k,t in ans.items()},np.sqrt(np.maximum(z,0))
def run(work,select=()):
    out={}
    with library()as api:
        for E,i,V,g in branches():
            s=code(E)
            if V or (select and s not in select):continue
            tags,L,D,S=profile(g,V)
            lag,X,R,key,G=load0(work/(s+'.npz'))[2:]
            assert np.allclose(L[:,:,:30,:8],X)
            mat,stats=rawgram(E,i,D[:,:8],api)
            pair,link=fold(np.array(tags),L,mat)
            raw0=channels(work/(s+'.npz'))
            old=norm(combine(raw0))
            rec={}
            for m,t in pair.items():
                a=raw0.pop((m,m-1,1,2,0))
                b=raw0.pop((m,m,2,2,0))
                assert np.max(abs(t[0]-a))<1e-10
                assert np.max(t[1]-b)<1e-10
                rec[str(m)]=norm(np.linalg.norm(np.concatenate([np.array([a,b]),t]),axis=1)).tolist()
                raw0[m,0,0,0,0]=t[2]
            oldlink=raw0.pop((6,7,2,1,0))
            assert np.max(link-oldlink)<1e-10
            raw0[6,7,2,1,0]=link
            updated=combine(raw0)
            energy={str(m):sum(v for (k,*_),v in raw0.items()if k==m).tolist()for m in (6,7)}
            out[s]=dict(stats=stats.tolist(),pair=rec,transfer=norm(np.linalg.norm(np.stack([oldlink,link]),axis=1)).tolist(),old=old.tolist(),updated=norm(updated).tolist(),envelope=energy)
            print(s,rec,out[s]['transfer'],old[6:],out[s]['updated'][6:],flush=True)
    return out
if __name__=='__main__':
    path=folder/'signed.json'
    ans=run(Path(sys.argv[1]),[u for u in sys.argv[2:]if u in ('a','d')])
    if '--store'in sys.argv:
        assert len(ans)==2
        with path.open('x',encoding='ascii')as h:json.dump(ans,h,separators=(',',':'));h.write('\n')
    elif path.exists():
        old=json.loads(path.read_bytes())
        for i,v in ans.items():np.testing.assert_allclose(v['updated'],old[i]['updated'],rtol=2e-7,atol=1e-12)
