"""A frequency dual for a group of unknown signed mean terms, priced by rank only."""
import sys,json
from pathlib import Path
desk=Path(__file__).resolve().parent
sys.path.insert(0,str(desk.parent/'density_fenchel'))
from charge import *
def evaluate(n,params=None):
    V,M,eps,_,_,_,P,_,_=assemble()
    N={j:F(x) for j,x in enumerate(n,6)}
    assert list(N)==list(P)
    size=sum(x*x for x in N.values())
    if params is None:
        A=np.array((V+M)[:5,:5],float)
        mats={i:np.array(x[:5,:5],float)for i,x in P.items() if i<=8}
        def objective(y):
            w=np.r_[1.,y]
            return (w@A@w*float(size/alpha))**.5+sum(float(N[i])*(w@m@w)**.5 for i,m in mats.items())
        start=[-.49,-.08,-.09,.08]
        y=minimize(objective,start,method='BFGS',tol=1e-10).x
        params=[round(float(x)*10**10) for x in y]
    z=np.array([F(1),*[F(t,10**10)for t in params],F(0)],dtype=object)
    d=z@V@z
    inv=(root(z@M@z)+np.abs(z)@eps)**2
    a=root((d+inv)*size/alpha)/(2*k)
    b={str(i):N[i]*root(z@m@z)/(2*k)for i,m in P.items()}
    return dict(inputs=n,params=params,direct=upward(d),inverse=upward(inv),norm=upward(root(size)),
        common=upward(a),offsets={j:upward(y)for j,y in b.items()},total=upward(a+sum(b.values())))
if __name__=='__main__':
    print(json.dumps(evaluate(['1.181','.623','2.943','1.571','1.393']),indent=1))
