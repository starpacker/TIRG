"""Only the final vertex is reapplied to obtain cross-node metrics absent from the old diagonal."""
from pathlib import Path
import sys,os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
own=Path(__file__).resolve().parent
sys.path.insert(0,str(own.parent/'density_lag_onepair'))
import low6,middle
from merge import *
def small(api,t,w,five,s):
    i,H,B=low6.prev(five,s)
    group=sym[list(f.stab((i,)))]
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
    load(H,B);del H,B
    ids,T,meta=read(w,s)
    for b in range(0,len(ids),16000):
        rows=slice(b,b+16000)
        src=np.full(len(ids[rows]),255,hdtype)
        src['n']=6;src['h'][:,:6]=digest(ids[rows],6)
        n=load(src,T[rows])
    deg,rate,m=metrics(keys[:n]>>2,i)
    assert (keys[:n]%4==0).all()
    A=X[:n]
    out=np.zeros((6,3,10,10))
    for r in range(1,6):
        for j in range(3):
            U=A[:,10*j:10*j+10]
            out[r,j]=U.T@((m*(deg==r))[:,None]*U)
    return out
def central(api,w,five,s):
    # The compiled exchange evaluator already returns the lower Gram triangle.
    class Full(middle.Table):
        def diag(self,api):
            D=self.X.shape[1]
            G=np.zeros((D,D))
            assert api.norm(ct.byref(self),G.ctypes.data)==0
            return G+np.tril(G,-1).T
    env=dict(vars(middle),Table=Full)
    exec(inspect.getsource(middle.execute),env)
    out=[]
    for j in range(3):
        i,t=middle.collect(w,five,s,slice(j*10,(j+1)*10))
        out.append(np.array(env['execute'](api,i,t)['joint']))
        del t
    return np.stack(out)
def main(work,w,five):
    meta=json.loads((owner/'checked.json').read_bytes())['rows']
    for stage in ('low','middle'):
        fn=low6.lowerlib if stage=='low'else middle.middlelib
        t=spans_array((),raw())if stage=='low'else None
        with fn()as api:
            for s in 'ad':
                p=work/(s+stage+'.npy')
                if p.exists():continue
                a=small(api,t,w,five,s)if t is not None else central(api,w,five,s)
                diag=a.diagonal(axis1=-2,axis2=-1).reshape(-1,30)
                ref=np.asarray(meta[s][stage]['joint']).reshape(-1,30)
                print(stage,s,np.max(abs(diag-ref)),flush=True)
                np.testing.assert_allclose(diag,ref,rtol=1e-8,atol=1e-13)
                with p.open('xb')as g:np.save(g,a)
if __name__=='__main__':
    w=Path(sys.argv[3])if len(sys.argv)>3 else Path(tempfile.mkdtemp(prefix='tirg-onebern-'))
    print(w,flush=True)
    main(w,Path(sys.argv[1]),Path(sys.argv[2]))
