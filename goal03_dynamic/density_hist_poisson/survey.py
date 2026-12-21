"""Joint Gram of all four nonlinear Galerkin residuals, ranks seven and eight."""
from make import *
def survey(store,n):
    trial=np.load(store/'low.npz')
    with g.library('trace')as a:
        G=g.Graph(a)
        X=np.zeros((G.n,6))
        names=[i+j for i,j in records()]
        for j,name in enumerate(names):X[:,j]=trial[name]
        assert np.max(abs(X))<32
        V=np.zeros((n*9+1,6,6))
        st=np.zeros(2,'i8')
        a.inspectrows.argtypes=[g.ct.c_int]+[g.ct.c_void_p]*3
        rc=a.inspectrows(n,X.ctypes.data,V.ctypes.data,st.ctypes.data)
        assert not rc
        assert st.tolist()==read('density_phase_current/rank'+str(n))['counts']
        print(n,st.tolist(),np.diag(V.sum(axis=0)),flush=True)
        out=dict(n=n,counts=st.tolist(),norms={k:V[:,i,i].tolist()for i,k in enumerate(names)})
        p=store/('survey%d.json'%n)
        if p.is_file():assert out==json.loads(p.read_bytes())
        else:
            with p.open('x')as f:json.dump(out,f,indent=1)
if __name__=='__main__':
    for n in map(int,sys.argv[3:]):survey(Path(sys.argv[2]),n)
