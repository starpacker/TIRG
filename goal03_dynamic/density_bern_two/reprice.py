"""Two-early cost after projecting the time POLYNOMIAL before any norm."""
from gram import *
for d in ['density_move_p','density_force_p','density_bern_three']:
    sys.path.insert(0,str(home.parent/d))
import pweight,fockbound
from beta_move import Beta
from numpy.polynomial.legendre import legvander
@cache
def controls(n):
    if n==0:return np.eye(10)
    # From values at ten Gauss nodes to degree-9 Bernstein coefficients.
    x=np.arange(10)/9
    B=np.column_stack([comb(9,k)*x**k*(1.-x)**(9-k)for k in range(10)])
    L=f.Nodes(10)
    y=(np.arange(n)[:,None]+x)/n
    M=legvander(2*y-1,9)@L.inv
    T=np.linalg.solve(B,M).reshape(-1,10)
    np.testing.assert_allclose(T.mean(0),L.w,atol=4.e-14)
    np.testing.assert_allclose(T.sum(1),1.,atol=8.e-13)
    return T
def data(D,name,n):
    i,s,k=key(name)
    T=controls(n)
    B=np.zeros((3,11,len(T)))
    for row in range(3):
        for j in range(1,11):
            U=D[f'{name}_{row}_{j}']
            d=np.einsum('ji,rji->rj',T,T@U)
            B[row,j]=np.sqrt(np.maximum(0,d)).sum(0)
    E=B[0]**2
    Z=np.zeros((12,len(T)))
    q0=np.arange(11)[:,None]
    Z[1:]=np.sqrt(E+np.minimum(q0*E,B[1]**2))
    Z[:-2]+=np.minimum(np.sqrt(q0)*B[0],B[2])[1:]
    W={():E,(0,):Z**2/f.q(s[0][0])}
    return Beta(i,s,k,E,W,n,9)if n else pweight.Move(i,s,k,E,W)
def optimize(acc,g):
    def value(p):
        opts=[acc(p)]
        for j in range(12,117,4):
            b=1/p-1/j
            if b>=.125:opts.append(f.shift(acc.i,acc.s,acc.k,1/p,j)*(acc.norm(1/b)@acc.N.w))
        return min(opts)
    H={m:value(1/(.5-1/m))for m in range(4,25,2)}
    return [value(2),H[4],min(t*g[str(m)]for m,t in H.items()),g['2']]
def load(path):
    with np.load(path)as z:return {k:z[k]for k in z.files}
def evaluate(D,n):
    pweight.drift=fockbound.drift
    centers=json.loads((home.parent/'density_force_p/center.json').read_bytes())
    results={}
    for name in sorted({t.split('_')[0]for t in D}):
        acc=data(D,name,n)
        g=centers[str(tuple(sorted(map(abs,acc.i))))]['moments']
        results[name]=optimize(acc,g)
    assert len(results)==33
    value=aggregate(results,lambda _:True)
    print(n,value,file=sys.stderr,flush=True)
    return dict(all=value,rows=results)
if __name__=='__main__':
    D=load(home/'forms.npz')
    print(json.dumps({str(m):evaluate(D,m)for m in (0,1,4,12)},indent=1))
