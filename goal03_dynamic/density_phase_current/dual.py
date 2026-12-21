"""Galerkin normalized density trial. No positivity or exact closure assumed."""
from graph import *
def trial(G):
    def trans(x):return -G.rhs*G.transpose(G.lhs*x)
    b=G.rhs*G.transpose(np.zeros(G.n),1.)
    op=LinearOperator((G.n,G.n),trans,dtype='d')
    history=[]
    z,info=gmres(op,b,rtol=1e-12,atol=0.,restart=23,maxiter=12,callback=history.append,callback_type='pr_norm')
    assert info==0
    dual=G.lhs*z
    deg=np.array([len(h)for h in G.words])
    A=np.arange(1,G.n+1)
    gap=[]
    for t in [.13,1.3,27.03]:
        X=np.cos(t*A)*G.rhs
        Y=np.sin(1.1*A)*G.lhs
        a=G.apply(X)[1]@Y
        d=X@G.transpose(Y)
        gap.append(float(abs(a-d)))
    assert max(gap)<1e-8
    return dual,dict(rank_energy=np.bincount(deg,z*z).tolist(),
        rank_mass=np.bincount(deg,z*z/G.q).tolist(),iters=len(history),
        residual=np.linalg.norm(trans(z)-b),inner_product_check=gap,
        means={name:float(dual@G.vec(p)+p.get(b'',0))for name,p in prepare()})
def main(folder):
    with library()as a:
        G=Graph(a);d,n=trial(G)
        if folder:
            with (folder/'dual.npy').open('xb')as f:np.save(f,d)
        return n
if __name__=='__main__':print(json.dumps(main(Path(sys.argv[1])if len(sys.argv)>1 else None),indent=1))
