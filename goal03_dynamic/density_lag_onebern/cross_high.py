"""Lift the cached sixth-chaos contraction to 3 independent 10-by-10 Gram blocks."""
from cross_low import *
from gram import weights
@contextmanager
def lib():
    # Existing angular C emits same-time products. All off-diagonals within the
    # current cell follow from replacing those four products with outer products.
    g=(dest/'gram.c').read_text('utf8').replace('int best=SIZE;', 'int best=1<<28;')
    c=(owner/'cross.c').read_text('utf8')
    def replace(s,old,new):
        assert s.count(old)==1,old
        return s.replace(old,new)
    defs="""
static inline void accumulate(double*z,const double*X,const double*Y,double a){
    for(int cell=0;cell<3;cell++)
       for(int t=0;t<10;t++){
           double v=X[10*cell+t]*a;
           for(int b=0;b<10;b++)z[100*cell+10*t+b]+=v*Y[10*cell+b];
       }
}
"""
    g=replace(g,'static void bilinear(',defs+'static void bilinear(')
    g=replace(g,'for(int h=0;h<TIME;h++)ans[h]+=value*U[0][h]*V[0][h];','accumulate(ans,U[0],V[0],value);')
    g=replace(g,'for(int h=0;h<TIME;h++)ans[h]+=scale*A[i*TIME+h]*A[i*TIME+h];','accumulate(ans,A+i*TIME,A+i*TIME,scale);')
    c=replace(c,'for(int h=0;h<TIME;h++)ans[h]+=v*A[0][h]*D[0][h];','accumulate(ans,A[0],D[0],v);')
    a=c.index('                for(int h=0;h<TIME;h++){',c.index('double C1=w*.09'))
    b=c.index('\n                }',a)+len('\n                }')
    c=c[:a]+'''
                accumulate(ans+300,A[0],D[0],C0*u*v+C1*(u+v)+C2);
                accumulate(ans+300,A[0],D[1],C0*u+C1);
                accumulate(ans+300,A[1],D[0],C0*v+C1);
                accumulate(ans+300,A[1],D[1],C0);
''' +c[b:]
    c=replace(c,'for(int h=0;h<TIME;h++)ans[2*TIME+h]+=A[0][h]*(C0*D[1][h]+C1*D[0][h]);',
                 'accumulate(ans+600,A[0],D[1],C0);accumulate(ans+600,A[0],D[0],C1);')
    c=replace(c,'''            for(int h=0;h<TIME;h++){
                double z=A[a*TIME+h]*A[a*TIME+h];ans[h]+=z0*z;ans[TIME+h]+=z1*z;
            }''','''            accumulate(ans,A+a*TIME,A+a*TIME,z0);
            accumulate(ans+300,A+a*TIME,A+a*TIME,z1);''')
    with tempfile.TemporaryDirectory(prefix='tirg-bern-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        obj=Path(wd)/('p.dll'if os.name=='nt'else'p.so')
        file=Path(wd)/'sum.c'
        file.write_text(g+'\n'+c,encoding='utf8')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(file),'-o',str(obj)],cwd=wd,check=True)
        dll=ct.CDLL(str(obj))
        dll.fast6.argtypes=[ct.c_int]*2+[ct.c_void_p]*5+[ct.c_int]*3+[ct.c_void_p]*5
        dll.contraction.argtypes=[ct.c_int]*2+[ct.c_void_p]*5+[ct.c_int]*6+[ct.c_void_p]*5
        try:yield dll
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)
def prices(api,s,H,A,T,B):
    i=f.root['acd'.index(s)]
    G=sym[list(f.stab((i,)))]
    args=(G,u,K.astype(np.int32),iv,weights())
    assert H.dtype==T.dtype==np.uint8 and H.shape==(len(A),6) and T.shape==(len(B),5)
    assert A.dtype==B.dtype==np.float64 and A.shape[1]==B.shape[1]==30
    assert all(v.flags.c_contiguous for v in (*args,H,A,T,B))
    header=(idx[i],len(G),*(x.ctypes.data for x in args))
    previous=np.zeros((3,10,10))
    for j in range(4):
        z0=np.zeros_like(previous)
        v=api.contraction(*header,7,3,3,j,len(T),len(T),*(x.ctypes.data for x in (T,T,B,B,z0)))
        assert v>=0,v
        previous+=z0*(factorial(7)*comb(4,1+j)*comb(3,j)/comb(7,4))
    ans=np.zeros((3,3,10,10))
    for c in range(2,6):
        out=np.zeros_like(ans)
        v=api.fast6(*header,c,len(H),len(T),*(x.ctypes.data for x in (H,T,A,B,out)))
        assert v>=0,v
        print(s,c,v,flush=True)
        for q,(n,d,e)in enumerate([(8,3,3),(7,2,2),(7,2,3)]):
            j=c-n+d+e
            if 0<=j<=min(d,e):
                ans[q]+=out[q]*(factorial(n)*comb(n-d,c)*comb(d,j)/comb(n,n-e))
    X=np.stack([previous+ans[1]+2*ans[2],ans[0]])
    return (X+X.swapaxes(-2,-1))/2
def emit(api,s,w,five):
    ids,A,meta=read(w,s)
    H=np.zeros((len(ids),6),np.uint8)
    for j in range(0,len(ids),32000):H[j:j+32000]=digest(ids[j:j+32000],6)
    with np.load(five/(s+'5.npz'))as t:T=digest(t['ids'],5).astype('u1');B=t['T']
    data=prices(api,s,H,A,T,B)
    d=json.loads((owner/'checked.json').read_bytes())['rows'][s]['high']
    ref=np.stack([d['joint7'],d['n8']])
    chk=data.diagonal(axis1=-2,axis2=-1).reshape(-1,30)
    np.testing.assert_allclose(chk,ref,rtol=1.e-7,atol=1.e-13)
    print(s,'high gram error',np.max(abs(chk-ref)),flush=True)
    return data
def stage(w,five,work):
    with lib()as api:
        for s in 'ad':
            p=work/(s+'high.npy')
            if p.exists():continue
            q=emit(api,s,w,five)
            with p.open('xb')as fp:np.save(fp,q)
if __name__=='__main__':stage(*[Path(v)for v in sys.argv[1:4]])
