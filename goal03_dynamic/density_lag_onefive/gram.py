"""Exact multiway Gram of the high outgoing ranks, double arithmetic."""
from low import *
@contextmanager
def compiler():
    with tempfile.TemporaryDirectory(prefix='tirg-gram5-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        lib=Path(wd)/('p.dll'if os.name=='nt'else'p.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(dest/'gram.c'),'-o',str(lib)],cwd=wd,check=True)
        dll=ct.CDLL(str(lib))
        fn=dll.contraction
        fn.argtypes=[ct.c_int]*2+[ct.c_void_p]*5+[ct.c_int]*6+[ct.c_void_p]*5
        try:yield fn
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)
@cache
def weights():
    origin=16384;C=np.zeros((4,3,2*origin));C[0,0,origin]=1
    for j in (1,2,3):
        for k,l,w in zip(u,K,iv):
            cur=np.roll(C[j-1],int(k),axis=1)
            C[j,0]+=w*cur[0]
            C[j,1]+=w*(cur[1]+l*cur[0])
            C[j,2]+=w*(cur[2]+2*l*cur[1]+l*l*cur[0])
    np.testing.assert_allclose(C[:,0],shells(tuple(iv)),rtol=1e-12)
    return C
def evaluate(fn,i,inputs,n,d,e):
    H,A=inputs[n-d];R,B=inputs[n-e]
    assert H.shape==(len(A),n-d+1)and R.shape==(len(B),n-e+1)
    assert A.shape[1]==B.shape[1]==30
    grp=sym[list(f.stab((i,)))]
    args=(grp,u,K.astype(np.int32),iv,weights())
    assert grp.dtype==H.dtype==R.dtype==np.uint8 and u.dtype==np.int32 and B.dtype==A.dtype==np.float64
    assert all(z.flags.c_contiguous for z in (*args,H,R,A,B))
    levels=[]
    for j in range(min(d,e)+1):
        row=np.zeros(30)
        c=n-d-e+j
        k=fn(idx[i],len(grp),*(a.ctypes.data for a in args),
             n,d,e,j,len(H),len(R),*(x.ctypes.data for x in (H,R,A,B,row)))
        assert k>=0,k
        row*=factorial(n)*comb(n-d,c)*comb(d,j)/comb(n,n-e)
        levels.append(row)
    return np.stack(levels)
def prepared(w,s):
    i=f.root['acd'.index(s)]
    H,G=kernels((i,),[s])
    with np.load(w/(s+'5.npz'))as r:
        return i,{3:(np.asarray(H,np.uint8),np.ascontiguousarray(G[s][:,1:31])),4:(digest(r['ids'],5).astype(np.uint8),np.ascontiguousarray(r['T']))}
def large(fn,w,s):
    i,data=prepared(w,s)
    prior=json.loads((w/(s+'low.json')).read_bytes())[ 'old' ][6]
    res={}
    for n,d,e in [(6,3,3),(6,2,2),(6,3,2),(7,3,3)]:
        t=evaluate(fn,i,data,n,d,e)
        print(s,n,d,e,t.sum(axis=1),flush=True)
        res[str(100*n+10*d+e)]=t.tolist()
        if (n,d,e)==(6,3,3):np.testing.assert_allclose(prior,t.sum(axis=0),rtol=1e-8,atol=1e-13)
    return res
def combine(s,w):
    doc=json.loads((w/(s+'low.json')).read_bytes())
    gram=json.loads((w/(s+'gram.json')).read_bytes())
    entries={k:np.asarray(t).sum(axis=0)for k,t in gram.items()}
    A=np.array(doc['new']);B=np.array(doc['old']);C=np.array(doc['joint'])
    A[6]=entries['622'];A[7]=C[7]=entries['733']
    assert (entries['632']**2<=A[6]*B[6]*(1+1e-9)).all()
    C[6]=A[6]+B[6]+2*entries['632']
    for key,x in [('new',A),('old',B),('joint',C)]:doc[key]=x.tolist()
    doc['gram']=gram
    return doc
def cost(d):
    receipt={}
    for key in ('new','old','joint'):
        rows=[]
        for i,s in zip(f.root,'acd'):
            E=np.array(d[s][key])if s in d else np.zeros((8,30))
            row=sum(direct(i,(),k,E[:,k*10:k*10+10])for k in range(3))
            row[3]/=3
            rows.append(np.minimum(row,charge(np.pad(E,((0,0),(0,10))),i)))
        receipt[key]=fees(np.array(rows))
    prior=json.loads((top/'price.json').read_bytes())['unread']['0']
    np.testing.assert_allclose(receipt['old']['matrix'],prior['matrix'],rtol=1e-9,atol=1e-12)
    high=json.loads((dest.parent/'density_reflect_high/expanded.json').read_bytes())['budgets']['joint']['matrix']
    q=np.array(receipt['joint']['matrix']);q[:,:3]+=np.array(high)[:,:3]
    receipt['joint_plus_high']=fees(q)
    return receipt
def build(w,select=()):
    with compiler()as fn:
        for s in select or 'ad':
            p=w/(s+'gram.json')
            if p.exists():continue
            data=large(fn,w,s)
            with p.open('x',encoding='ascii')as h:json.dump(data,h,separators=(',',':'));h.write('\n')
    if select:return
    d={s:combine(s,w)for s in 'ad'}
    r=cost(d)
    print(r)
    return dict(rows=d,budgets=r)
if __name__=='__main__':
    report=build(Path(sys.argv[1]),[s for s in sys.argv[2:]if s in ('a','d')])
    path=dest/'checked.json'
    if '--store'in sys.argv and report:
        with path.open('x',encoding='ascii')as g:json.dump(report,g,separators=(',',':'));g.write('\n')
    if path.exists()and report:
        old=json.loads(path.read_bytes())
        for k in report['budgets']:np.testing.assert_allclose(old['budgets'][k]['matrix'],report['budgets'][k]['matrix'],rtol=1e-7,atol=1e-13)
