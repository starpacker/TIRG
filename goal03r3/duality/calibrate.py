"""Select the radial part of the discrete passive trial, using diagnostics only."""
import right as r
from odd import *
import poly
import diagnose
from collections import Counter
from pathlib import Path
def radial(idx):
    sh=diagnose.sh
    li=[np.flatnonzero(K==t) for t in sh]
    m=np.array([len(t)/2 for t in li])
    h=(sh+q[61])*np.sqrt(m)
    rows=[]
    def orbit(groups,coef):
        c=Counter()
        for v in poly.it.product(*groups):
            key=poly.mom.orb(tuple(v)+tuple(122-i for i in v))
            c[idx[key]]+=1
        row=np.zeros(len(idx))
        for k,d in c.items():row[k]=coef*d/sum(c.values())
        rows.append(row)
    for l,g in zip(li,h):orbit((l,),g)
    for i,j in zip(*np.triu_indices(len(li))):
        scale=h[i]*h[j]
        if i==j:scale/=np.sqrt(2+2/m[i])
        orbit((li[i],li[j]),scale)
    return np.array(rows)
def learn(idx):
    ar=np.load(Path(__file__).with_name('reg.npz'))
    H=ar['radial'][:,1:]
    levels=diagnose.sh
    n=np.array([(K==k).sum()/2 for k in levels])
    a,b=np.triu_indices(len(n))
    E=H[:,a]*H[:,b]
    E[:,a==b]-=1+2*H/np.sqrt(n)
    E[:,a==b]/=np.sqrt(2+2/n)
    X=np.column_stack((np.ones(len(H)),H,E))
    J=X.T*ar['w']
    coef=np.linalg.solve(J@X+np.eye(X.shape[1])*.0002,J@ar['target'][:,:3])
    return radial(idx).T@coef[1:]*1e-6
def refine(pack):
    tmp,basis,power,idx,ms,fac,obs,W=pack
    correction=learn(idx)
    proj=W[:16].copy()
    A,B=poly.mom.matrix(4)[1:]
    action=A+.02*B
    action.setdiag(0.)
    from scipy.sparse import diags
    operator=diags((1-lam)+lam*fac)+diags(lam*h*fac)@action
    for j in range(1,65):
        W[j]=operator.T@W[j-1]+correction@W[j-1,obs]
        if j==16:W[j]-=W[0]
    print('proxy change, x 1e6',np.sqrt((ms[:,None]*(W[1]-proj[1])**2).sum(0))*1e6)
    A=radial(idx)
    x=aux(np.random.default_rng(725130),24)/np.sqrt(q)
    err=abs(basis(x)@A.T-diagnose.features(x,None)[:,:len(A)]).max()
    print('radial polynomial error',err);assert err<1e-10
    return pack
if __name__=='__main__':
    r.prepare=lambda:refine(poly.prepare())
    # Different nodes from the regressions and right pilot.
    r.run(*map(int,sys.argv[1:]),seed=907776,file='calibrated.npz')
