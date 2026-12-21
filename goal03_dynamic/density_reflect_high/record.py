"""Sum GG^T over the old word, without expanding any high-rank source."""
from lag import *
@contextmanager
def binary():
    with tempfile.TemporaryDirectory(prefix='tirg-subset-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        dest=Path(wd)/('p.dll'if os.name=='nt'else'p.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(folder/'record.c'),'-o',str(dest)],cwd=wd,check=True)
        api=ct.CDLL(str(dest))
        p=ct.c_void_p;j=ct.c_int
        api.start.argtypes=[j,j,p,p,j,j,p,p]
        api.addwords.argtypes=[p,p,j,j]
        api.stopraw.restype=None
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def decode(z):
    n=z%8;a=z//8%2+1
    k=z//16%64
    p=z//1024%2199-1099
    r=z//(1024*2199)
    return n,a,k,p,r
def load(E,i,V,g,api,rank):
    tags,L,D,S=profile(g,V)
    assert len(V)<3 and set(E)==set(V)|{i}
    big=len(V)==0
    r=min(rank,24 if big else 8)
    cap=160000
    lag=np.ascontiguousarray(L[:,:,:30,:r])
    D=np.ascontiguousarray(D[:,:r])
    keys=np.zeros(cap,'i8')
    gram=np.zeros((cap,r,r))
    labels=[idx[t]for t in V]+[-1]*(2-len(V))
    codes=(f.ix.astype('i4')@np.array([1,13,169],'i4')).astype('i4')
    kin=((q-2974)//9000).astype('i4')
    y=api.start(r,cap,codes.ctypes.data,kin.ctypes.data,*labels,keys.ctypes.data,gram.ctypes.data)
    assert not y
    path,meta=paths(E)
    info=json.loads(meta.read_bytes())
    rawfile=np.memmap(path,dtype=hdtype,mode='r')
    assert sha256(rawfile).hexdigest()==info['sha256']
    s=0
    for j in range(info['parts']):
        x=np.fromfile(base/code(E)/(str(j)+'.raw'),dtype=rawrow)
        w=x['i']>>20
        starts=np.r_[0,np.flatnonzero(w[1:]!=w[:-1])+1]
        mat=csr_matrix((x['v'],x['i']%2**20,np.r_[starts,len(x)]),shape=(len(starts),len(D)))
        h=rawfile[s:s+len(starts)]
        s+=len(h)
        assert np.min(h['n'])>0 and np.max(h['n'])+len(V)<=7
        u=np.ascontiguousarray(mat@D)
        n=api.addwords(h.ctypes.data,u.ctypes.data,len(h),len(V))
        assert n>=1,n
    api.stopraw()
    assert s==len(rawfile)
    print(code(E),r,n,round(S[r]/S[0],11),flush=True)
    return tags,lag,S,keys[1:n].copy(),gram[1:n].copy()
def run(dst,rank):
    with binary()as api:
        for E,i,V,g in branches():
            name=dst/(code(E)+'.npz')
            if name.exists():continue
            tags,L,S,K,G=load(E,i,V,g,api,rank)
            with name.open('xb')as out:np.savez(out,tags=tags,L=L,S=S,K=K,G=G,V=[idx[x]for x in V],i=idx[i])
if __name__=='__main__':
    dst=Path(sys.argv[1])if len(sys.argv)>1 else Path(tempfile.mkdtemp(prefix='tirg-rh-'))
    print(dst,flush=True)
    run(dst,int(sys.argv[2])if len(sys.argv)>2 else 8)
