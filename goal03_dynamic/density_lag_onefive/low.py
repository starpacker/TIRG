"""Full fourth vertex through chaos five, combining the first four pre-orders by direction."""
from input5 import *
def pre(s):
    i=f.root['acd'.index(s)]
    H,W=kernels((i,),[s])
    small=json.loads((here/'signed3.json').read_bytes())[s]
    X=np.vstack([W[s][:,1:31],np.array([row[1:31]for row in small.values()])])
    codes0=H+[tuple(bytes.fromhex(h))for h in small]
    return i,codes0,X
def screen(w,s,api,ops):
    with np.load(w/(s+'5.npz'))as g:
        U=g['T'];I=digest(g['ids'],5)
        note=json.loads(g['meta'].item())
        norm=g['norm'].item()
    i,H,W=pre(s)
    group=sym[list(f.stab((i,)))]
    args=(np.empty(0,np.uint8),group,f.ix.astype(np.int32),iv,*ops)
    init=np.zeros(len(I)+len(H),hdtype)
    init['n'][:len(I)]=5
    init['h'][:len(I),:5]=I
    for j,row in enumerate(H,len(I)):
        init[j]['n']=len(row)
        init[j]['h'][:len(row)]=row
    A=np.zeros((8,30));B=np.zeros_like(A);C=np.zeros_like(A)
    prior=json.loads((top/'dynamic.json').read_bytes())['rows'][s]['kernel']
    cap=120000
    edges=[]
    for n in range(1,6):
        tags=np.empty(cap,np.uint64)
        M=np.zeros((cap,30))
        api.open_table(30,cap,tags.ctypes.data,M.ctypes.data)
        def collect(t,X):
            count=api.mark(len(t),n,0,len(group),cap,*(v.ctypes.data for v in (*args,t,X)))
            assert count>0
            assert (tags[:count]%4==0).all()
            rank,_,weight=metrics(tags[:count]>>2,i)
            assert (rank==n).all()
            return weight@(M[:count]*M[:count])
        A[n]=collect(init[:len(I)],U)
        C[n]=collect(init[len(I):],W)
        B[n]=np.array(prior[n])[:30]
        edges.append(int(api.stat_table()))
        print(s,n,edges[-1],np.sqrt(A[n].sum()),np.sqrt(C[n].sum()),flush=True)
    B[6]=np.array(prior[6])[:30]
    assert np.max(np.abs(np.asarray(prior)[:,30:]))<1e-18
    # Independent check of the matrix Cauchy constraints on the full lower ranks.
    assert np.max(np.abs(np.sqrt(A[:6])-np.sqrt(B[:6]))-np.sqrt(C[:6]))<1e-10
    assert np.max(np.sqrt(C[:6])-np.sqrt(A[:6])-np.sqrt(B[:6]))<1e-10
    return dict(count=len(I),sources=note,integral=norm,edges=edges,new=A.tolist(),old=B.tolist(),joint=C.tolist())
def run(w,select=()):
    ops=spans_array((),raw())
    with native5()as api:
        for s in select or 'ad':
            path=w/(s+'low.json')
            if path.exists():continue
            d=screen(w,s,api,ops)
            with path.open('x',encoding='ascii')as g:json.dump(d,g,separators=(',',':'));g.write('\n')
if __name__=='__main__':run(Path(sys.argv[1]),sys.argv[2:])
