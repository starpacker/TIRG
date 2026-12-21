"""High n=7 and n=8 full-output inner products. Derivative of signed input, including mixed projection."""
from merge import *
@contextmanager
def native_high():
    with tempfile.TemporaryDirectory(prefix='tirg-x6-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        lib=Path(wd)/('p.dll'if os.name=='nt'else'p.so')
        file=Path(wd)/'sum.c'
        src=(dest/'gram.c').read_text('utf8').replace('SIZE=1<<21','SIZE=1<<28')
        assert 'SIZE=1<<28'in src and 'B H[6]'in src
        file.write_text(src+'\n'+(owner/'cross.c').read_text('utf8'),encoding='utf8')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(file),'-o',str(lib)],cwd=wd,check=True)
        dll=ct.CDLL(str(lib))
        fn=dll.fast6
        fn.argtypes=[ct.c_int]*2+[ct.c_void_p]*5+[ct.c_int]*3+[ct.c_void_p]*5
        try:yield fn
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)
def run_gram(fn,i,P,Q):
    G=sym[list(f.stab((i,)))]
    args=(G,u,K.astype(np.int32),iv,weights())
    H,A=P;R,B=Q
    assert H.dtype==R.dtype==np.uint8 and H.shape==(len(A),6) and R.shape==(len(B),5)
    assert A.dtype==B.dtype==np.float64 and A.shape[1]==B.shape[1]==30
    assert all(q.flags.c_contiguous for q in (*args,H,A,R,B))
    levels={'833':[],'722':[],'723':[]}
    for c in range(2,6):
        X=np.zeros((3,30))
        v=fn(idx[i],len(G),*(a.ctypes.data for a in args),c,len(H),len(R),*(a.ctypes.data for a in (H,R,A,B,X)))
        assert v>=0,v
        print('c',c,'records',v,X.sum(axis=1),flush=True)
        for j,(n,d,e)in enumerate([(8,3,3),(7,2,2),(7,2,3)]):
            l=c-n+d+e
            if not 0<=l<=min(d,e):
                assert not X[j].any()
                continue
            v=factorial(n)*comb(n-d,c)*comb(d,l)/comb(n,n-e)
            levels[str(100*n+10*d+e)].append((v*X[j]).tolist())
    return levels
def sixgram(fn,w,five,s):
    ids,T,meta=read(w,s)
    H=np.zeros((len(ids),6),np.uint8)
    for k in range(0,len(H),32000):H[k:k+32000]=digest(ids[k:k+32000],6)
    i=f.root['acd'.index(s)]
    with np.load(five/(s+'5.npz'))as t:P=digest(t['ids'],5).astype('u1');A=t['T']
    old=json.loads((dest/'checked.json').read_bytes())['rows'][s]['joint'][7]
    d=run_gram(fn,i,(H,T),(P,A))
    u,v,z=[np.sum(d[k],axis=0)for k in ('833','722','723')]
    assert (z*z<=v*np.array(old)*(1+1.e-9)).all() and min(u)>=0 and min(v)>=0
    print(s,u.sum(),v.sum(),z.sum(),flush=True)
    return dict(gram=d,n8=u.tolist(),n7=v.tolist(),joint7=(v+old+2*z).tolist())
def stage_high(w,five,sel):
    with native_high()as fn:
        for s in sel or 'ad':
            p=w/(s+'6high.json')
            if p.exists():continue
            r=sixgram(fn,w,five,s)
            with p.open('x')as g:json.dump(r,g,separators=(',',':'))
if __name__=='__main__':stage_high(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:])
