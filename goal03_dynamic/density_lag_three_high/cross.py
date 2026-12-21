"""Check one- and two-leg mixed marginal reductions using full ordered force splits."""
from angular import *
def split(j,r):
    if r==2:P=np.arange(123).reshape(-1,1)
    else:P=np.stack(np.meshgrid(np.arange(123),np.arange(123)),axis=-1).reshape(-1,2)
    grid=np.full(32769,-1,int)
    grid[16384+mom]=np.arange(123)
    v=grid[16384+mom[j]-mom[P].sum(axis=1)]
    Q=np.column_stack([P[v>=0],v[v>=0]])
    assert np.all(f.ix[Q].sum(axis=1)==f.ix[j])
    g=-1./6 if r==3 else -.412-.18*np.einsum('ij,ij->i',f.ix[Q[:,0]],f.ix[Q[:,1]])
    w=factorial(r)*g**2*iv[Q].prod(axis=1)/iv[j]
    return Q,w
def check():
    T,B=table()
    p,lookup=convolution()
    err=0.;cases=0
    for n,r in ((4,3),(5,2),(5,3)):
        orbit=[int(i)for i in order]+[idx[(0,3,0)],idx[(1,-2,2)],idx[(2,-1,-1)]]
        V=np.array(orbit)
        R=np.array([[122-j,idx[(1,0,0)],61]+([61]if n==5 else []) for j in V])
        unscaled=spectral()[r,orbit_codes]*(q/1000.)[:,None]
        Qall=[split(j,r)for j in V]
        for (a,b),theta in sorted(T.items()):
            if n-1+r-a+b<4:continue
            M=theta[16384+p[:,None]+mom]@B[r]
            got=marginals(V,R,n,r,a,theta,M,lookup,unscaled)
            for t,j in enumerate(V):
                Q,w=Qall[t]
                H=np.column_stack([np.repeat(R[t,None],len(Q),axis=0),Q])
                fold=sum(theta[16384+mom[H[:,s]].sum(axis=1)]for s in combinations(range(H.shape[1]),a))
                want=np.bincount(K[Q].sum(axis=1),weights=fold*w,minlength=28)
                error=np.max(abs(want-got[t]))/max(np.max(abs(want)),1.e-100)
                assert error<2.e-11,(n,r,j,a,b,error)
                err=max(err,error);cases+=1
    return dict(cases=cases,worst=float(err))
if __name__=='__main__':
    data=check()
    print(data)
    p=stage/'cross.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(data,g,indent=1);g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        assert data['cases']==old['cases']
