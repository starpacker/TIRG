"""Actual lower ranks of the fourth derivative, before and after adding the sixth input."""
from merge import *
@contextmanager
def lowerlib():
    src=inspect.getsource(input5.native5).replace('def native5()', 'def tempbuilder()')
    src=src.replace('if(n-r>top||n+r<top||((n-r-top)&1))return 1;','if(n-r>top)return 1;')
    src=src.replace('if(n!=top)return 0;','if(n>top||!n)return 0;')
    env=dict(vars(input5));exec(src,env)
    with env['tempbuilder']()as a:yield a
def prev(w,s):
    i,H,W=pre(s)
    with np.load(w/(s+'5.npz'))as t:I=digest(t['ids'],5);U=t['T']
    init=np.zeros(len(I)+len(H),hdtype)
    init['n'][:len(I)]=5
    init['h'][:len(I),:5]=I
    for j,row in enumerate(H,len(I)):
        init[j]['n']=len(row)
        init[j]['h'][:len(row)]=row
    return i,init,np.ascontiguousarray(np.vstack([U,W]))
def step(api,w,five,s,t):
    i,H,B=prev(five,s);group=sym[list(f.stab((i,)))]
    args=(np.empty(0,np.uint8),group,f.ix.astype(np.int32),iv,*t)
    cap=130000
    X=np.zeros((cap,30))
    keys=np.empty(cap,np.uint64)
    api.open_table(30,cap,keys.ctypes.data,X.ctypes.data)
    def load(A,Y):
        assert Y.flags.c_contiguous and A.flags.c_contiguous and Y.shape==(len(A),30)
        n=api.mark(len(A),5,0,len(group),cap,*(v.ctypes.data for v in (*args,A,Y)))
        assert n>=0
        return n
    def metric(n):
        deg,rate,m=metrics(keys[:n]>>2,i)
        assert (keys[:n]%4==0).all()
        return np.array([(m*(deg==r))@(X[:n]*X[:n])for r in range(6)])
    m=load(H,B)
    A=metric(m);old=X[:m].copy()
    reduced=json.loads((dest/'checked.json').read_bytes())['rows'][s]['joint']
    np.testing.assert_allclose(A,reduced[:6],rtol=1e-7,atol=1e-12)
    del H,B
    ids,T,meta=read(w,s)
    for b in range(0,len(ids),16000):
        rows=slice(b,b+16000)
        src=np.full(len(ids[rows]),255,hdtype)
        src['n']=6;src['h'][:,:6]=digest(ids[rows],6)
        n=load(src,T[rows])
    C=metric(n)
    X[:m]-=old
    D=metric(n)
    print(s,n,api.stat_table(),np.sqrt(A).sum(axis=1),np.sqrt(C).sum(axis=1),flush=True)
    return dict(old=A.tolist(),joint=C.tolist(),add=D.tolist(),events=int(api.stat_table()),rows=n)
def flow(w,five,sel):
    t=spans_array((),raw())
    with lowerlib()as api:
        for s in sel or 'ad':
            p=w/(s+'6low.json')
            if p.exists():continue
            r=step(api,w,five,s,t)
            with p.open('x')as h:json.dump(r,h,separators=(',',':'))
if __name__=='__main__':flow(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:])
