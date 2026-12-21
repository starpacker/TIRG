"""Incoming enumeration by degree and total kinetic frequency."""
from graph import *
def evaluate(dest,n):
    with library('trace')as a:
        G=Graph(a)
        names=['a','c','ad','ac','dc','ae']
        with np.load(dest/'solution.npz')as src:
            assert src.files==names
            x=np.stack([src[k]for k in names],axis=1)
        assert x.flags.c_contiguous and x.shape==(G.n,6)
        a.inspectrows.argtypes=[ct.c_int]+[ct.c_void_p]*3
        V=np.zeros((n*9+1,6,6))
        stat=np.zeros(2,'i8')
        rc=a.inspectrows(n,x.ctypes.data,V.ctypes.data,stat.ctypes.data)
        assert rc==0 and stat[0]=={7:2361188,8:31142228}[n],(rc,stat)
        V+=np.tril(V,-1).transpose(0,2,1)
        R=V.sum(axis=0)
        return dict(n=n,counts=stat.tolist(),names=names,norm=np.sqrt(R.diagonal()).tolist(),gram=R.tolist(),layers=V.tolist())
if __name__=='__main__':print(json.dumps(evaluate(Path(sys.argv[1]),int(sys.argv[2])),indent=1))
