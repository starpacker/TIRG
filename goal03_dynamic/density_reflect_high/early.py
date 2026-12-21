"""Extension of the signed directional Gram to V already born, before D4."""
from moments import *
@contextmanager
def earlylibrary():
    s=(folder/'fiber.c').read_text('utf8')
    assert s.count('API int evaluate(')==1
    s=s.replace('#include "../density_oct/basis.c"','#include "'+(folder.parent/'density_oct/basis.c').as_posix()+'"')
    header=(folder/'moments.h').read_text('utf8').split('static int highborn(')[0]+(folder/'early.h').read_text('utf8')
    s=s.replace('    int a0[32]', '    REQUIRE(!formAngles(phi,r,result)&&!highborn(src,n,coef));\n    int a0[32]')
    assert s.count('for(int u=0;u<n;u++){')==1
    s=s[:s.index('    for(int u=0;u<n;u++){')]+'''    REQUIRE(!transfer(src,n,coef,r,mark));
'''+s[s.index('    U*X=malloc'):]
    s=s.replace('API int evaluate(',header+'\nAPI int evaluate(const double*phi,double*result,')
    s=s.replace('            int t=(m-4)','''            int wave=w[mark];for(int q=0;q<m;q++)wave+=w[g[q]];
            int mode=m==6?0:angular[OFFSET-wave];
            REQUIRE(mode>=0);
            if(m==6)tally(g,m,0,0,k,wt,val,NULL,7);
            else tally(g,m,2,mode,k,wt,val+r,val,m+1);
            int t=(m-4)''')
    s=s.replace('free(X);free(Y);','free(mom0);free(tail3);free(X);free(Y);')
    with tempfile.TemporaryDirectory(prefix='tirg-early-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        src=Path(wd)/'early.c';src.write_bytes(s.encode())
        dest=Path(wd)/('p.dll'if os.name=='nt'else'p.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(src),'-o',str(dest)],cwd=wd,check=True)
        api=ct.CDLL(str(dest))
        p=ct.c_void_p;j=ct.c_int
        api.init.argtypes=[p,p,p]
        api.set_early.argtypes=[j,j]
        api.evaluate.argtypes=[p,p,p,j,p,j,j,p,p,j,p,p]
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def stage_extra(work,select=()):
    with earlylibrary()as api:
        for E,i,V,g in branches():
            if not V or (select and code(E)not in select):continue
            p=work/(code(E)+'_angular.npz')
            if p.exists():continue
            tags,L,D,S=profile(g,V)
            r=8
            assert len(V)in (1,2) and not api.set_early(idx[V[0]],idx[V[1]]if len(V)==2 else -1)
            A,G,stats=sample(E,i,D[:,:r],api)
            with p.open('xb')as stream:
                np.savez(stream,stats=stats,tags=np.array(tags),L=L[-1,:,:30,:r],A=A,G=G,phi=forces())
            x=np.trace(A.sum(1),axis1=1,axis2=2)
            print(code(E),np.sqrt(np.maximum(0,x/x[:,-1:]/forces().max(0))),flush=True)
if __name__=='__main__':stage_extra(Path(sys.argv[1]),sys.argv[2:])
