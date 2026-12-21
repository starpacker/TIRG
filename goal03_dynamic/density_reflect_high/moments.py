"""Fourth-vertex angular moments after actual signed pair contraction and pure emissions."""
from fiber import *
from math import comb
hooks=[(4,0),(3,0),(3,1),(2,1),(2,2),(1,2),(1,3),(0,0)]
branch=[(6,3),(7,3),(8,3),(9,3),(8,2),(6,2),(7,2),(6,0)]
@contextmanager
def build():
    s=(folder/'fiber.c').read_text('utf8')
    assert s.count('API int evaluate(')==1
    s=s.replace('#include "../density_oct/basis.c"','#include "'+(folder.parent/'density_oct/basis.c').as_posix()+'"')
    s=s.replace('API int evaluate(',(folder/'moments.h').read_text('utf8')+'\nAPI int evaluate(const double*phi,double*result,')
    s=s.replace('    int a0[32]','    REQUIRE(!formAngles(phi,r,result)&&!highborn(src,n,coef));\n    int a0[32]')
    s=s.replace('            int t=(m-4)','''            int wave=w[mark];for(int q=0;q<m;q++)wave+=w[g[q]];
            int mode=m==6?0:angular[OFFSET-wave];
            REQUIRE(mode>=0);
            if(m==6)tally(g,m,0,0,k,wt,val,NULL,7);
            else tally(g,m,2,mode,k,wt,val+r,val,m+1);
            int t=(m-4)''')
    s=s.replace('free(X);free(Y);','free(mom0);free(tail3);free(X);free(Y);')
    with tempfile.TemporaryDirectory(prefix='tirg-angular-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        src=Path(wd)/'wave.c';src.write_bytes(s.encode())
        dest=Path(wd)/('p.dll'if os.name=='nt'else'p.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(src),'-o',str(dest)],cwd=wd,check=True)
        api=ct.CDLL(str(dest))
        p=ct.c_void_p;j=ct.c_int
        api.init.argtypes=[p,p,p]
        api.evaluate.argtypes=[p,p,p,j,p,j,j,p,p,j,p,p]
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
@cache
def forces():
    raw=np.zeros((32768,8));raw[:,-1]=1
    for (P,R),v in f.vertices().items():
        u=(len(P),len(R))
        if u not in hooks:continue
        def perm(x):return factorial(len(x))//prod(factorial(h)for h in Counter(x).values())
        k=sum(f.ix[j]@[1,32,1024]for j in P)
        raw[16384+k,hooks.index(u)]+=v*v/(perm(P)*perm(R))
    return raw
def sample(E,i,U,api):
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
    phi=forces()
    result=np.zeros((8,64,r,r,8))
    print('pilot',code(E),r,len(H),flush=True)
    with tempfile.TemporaryDirectory(prefix='tirg-rma-')as w:
        files=(ct.c_char_p*64)(*(os.fsencode(Path(w)/str(n))for n in range(64)))
        rc=api.evaluate(phi.ctypes.data,result.ctypes.data,H.ctypes.data,len(H),X.ctypes.data,r,root,files,table.ctypes.data,len(items),G.ctypes.data,stats.ctypes.data)
        assert rc==0,rc
    print(code(E),r,stats,flush=True)
    i,j=np.tril_indices(r)
    result[:,:,j,i]=result[:,:,i,j]
    # Check every angular average against its global HS bound.
    for j,(a,_)in enumerate(hooks):
        for t,(m,_)in enumerate(branch):
            result[t,:,:,:,j]/=comb(m,a)
    hi=phi.max(axis=0)
    ref=np.diagonal(result,axis1=2,axis2=3)
    assert np.all(ref<=ref[:,:,-1:]*hi[None,None,:,None]*(1+1e-9)+1e-18)
    return result,G,stats
def stage(work,select=()):
    with build()as api:
        for E,i,V,g in branches():
            if V or (select and code(E)not in select):continue
            p=work/(code(E)+'_angular.npz')
            if p.exists():continue
            tags,L,D,S=profile(g,V)
            r=8
            A,G,stats=sample(E,i,D[:,:r],api)
            with p.open('xb')as stream:
                np.savez(stream,stats=stats,tags=np.array(tags),L=L[0,:,:30,:r],A=A,G=G,phi=forces())
            x=np.trace(A.sum(1),axis1=1,axis2=2)
            print(code(E),np.sqrt(np.maximum(0,x/x[:,-1:]/forces().max(0))),flush=True)
if __name__=='__main__':
    dst=Path(sys.argv[1])if len(sys.argv)>1 else Path(tempfile.mkdtemp(prefix='tirg-angle-'))
    print(dst,flush=True)
    stage(dst,sys.argv[2:])
