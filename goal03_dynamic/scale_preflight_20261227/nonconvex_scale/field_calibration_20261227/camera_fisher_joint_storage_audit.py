"""Synthetic Hermite camera smoothing and camera-weighted storage completion."""
import itertools,math,json
import numpy as np
from pathlib import Path
from scipy.special import eval_hermitenorm
def hermite():
    lam=np.array([.2,2.,100.]);rows=[]
    for alpha in [(1,0,0),(0,2,0),(1,1,1),(0,0,4)]:
        Q=0.;partial=[]
        for m in range(sum(alpha)+1):
            Q=sum(math.prod(math.comb(a,b)*l**(-b) for a,b,l in zip(alpha,beta,lam))
                  for beta in itertools.product(*[range(a+1)for a in alpha]) if sum(beta)<=m)
            partial.append(float(1/Q))
        exact=math.prod((l/(1+l))**a for a,l in zip(alpha,lam))
        assert abs(partial[-1]-exact)<1e-12
        rows.append(dict(alpha=alpha,variance=lam.tolist(),inverse_form_by_order=partial,exact_Gaussian_channel_squared=exact))
    return rows
def complete(U,F,y,eta):
    M=eta*np.eye(len(y))+(1-eta)*F
    D=eta*np.eye(U.shape[1])-U.T@M@U
    v=U.T@M@y;ev=np.linalg.eigvalsh(D);assert ev.min()>0
    G=y@M@y+v@np.linalg.solve(D,v)
    x=np.linalg.solve(D,v)
    value=(y+U@x)@M@(y+U@x)-eta*(x@x)
    assert abs(G-value)<1e-9
    return G,ev.min()
def main():
    rng=np.random.default_rng(202612271010);maxviolation=0.;maxerr=0.
    for i in range(200):
        n=5;u=rng.normal(size=(n,n));u*=.65/np.linalg.norm(u,2)
        z=rng.normal(size=(n,n));F=z@z.T/np.linalg.norm(z@z.T,2);eta=.45
        y=rng.normal(size=n);G,d=complete(u,F,y,eta);x=rng.normal(size=n)
        p=y+u@x;val=eta*(p@p-x@x)+(1-eta)*(p@F@p)
        maxviolation=max(maxviolation,float(val-G))
    # Small camera weight on slow hidden singular mode.
    U=np.diag([.95,.2]);F=np.diag([.001,1.]);y=np.array([1.,0.])
    ex=[]
    for eta in [1.,.5,.2,.1,.05]:
        G,d=complete(U,F,y,eta);ex.append(dict(eta=eta,source_bound=G,min_damping=d))
    out=dict(scope='synthetic Gaussian Hermite exact transfer and matrix storage completion, no actual physical camera evidence',seed=202612271010,hermite=hermite(),max_bound_violation=maxviolation,diagonal_example=ex)
    Path('camera_fisher_joint_storage_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
