"""Search candidates. Only force_modes.py supplies numerical bounds."""
from force_modes import *
import numpy as np
from scipy.optimize import linprog,minimize_scalar
from scipy.sparse import csr_matrix
@cache
def mat(r):return np.array(cost(r),dtype=float).T.copy()
def solve(name,steps=28):
    p,terms=problem(name)
    feat=labels(terms)
    idx={z:i for i,z in enumerate(feat)}
    fp={r:[i for z,i in idx.items() if z[0]==r] for r in ranks}
    matrices={}
    for r in ranks:
        G=np.zeros((len(fp[r]),len(K)*D.M))
        for a,i in enumerate(fp[r]):
            _,l,h,g=feat[i]
            b=np.array(D.box(h,g),dtype=float)/float(one)
            for j in (range(len(K)) if l<0 else [l]):
                G[a,D.M*j:D.M*(j+1)]=b*(K[j] if l==-2 else 1)
        matrices[r]=G
    theta=np.zeros(len(feat))
    for r,a in fp.items():
        if a:theta[a]=matrices[r].mean(axis=1)/np.max(mat(r).mean(axis=1))
    I=[];J=[];V=[];b=[];slices=[];cs=[]
    for c,row in terms:
        cs.append(float(c))
        for arr in row:
            start=len(b)
            for u,d in arr:
                for z,t in d.items():
                    I.append(len(b));J.append(idx[z]);V.append(float(t))
                b.append(float(u))
            slices.append((start,len(b)))
    A=csr_matrix((V,(I,J)),shape=(len(b),len(feat)))
    b=np.array(b)
    cs=np.array(cs)
    start=np.array([a for a,z in slices])
    def values(x):return b*np.exp(A@np.log(np.maximum(x,1.e-70)))
    def evaluate(x):
        v=np.minimum.reduceat(values(x),start)
        roots=(v**(1/p)).reshape(len(terms),-1)
        return cs@(roots.sum(axis=1)**p)
    best=np.inf
    for it in range(steps):
        full=values(theta)
        pick=np.array([a+np.argmin(full[a:z]) for a,z in slices])
        roots=(full[pick]**(1/p)).reshape(len(terms),-1)
        v=roots.sum(axis=1)
        val=cs@(v**p)
        weights=(roots*(cs*v**(p-1))[:,None]).ravel()
        grad=(weights@A[pick,:])/np.maximum(theta,1.e-70)
        trial=np.zeros_like(theta)
        dual={}
        fee=val-grad@theta
        for r,a in fp.items():
            H=mat(r)
            q=matrices[r].T@grad[a]
            factor=100/max(np.max(q),val)
            sol=linprog(-q*factor,A_ub=H,b_ub=np.ones(len(H)),method='highs-ds')
            if not sol.success:
                sol=linprog(-q*factor,A_ub=H,b_ub=np.ones(len(H)),method='highs-ipm')
            assert sol.success,(r,sol.message,q.min(),q.max(),np.max(H))
            trial[a]=matrices[r]@sol.x
            d=np.maximum(-sol.ineqlin.marginals/factor,0)
            dual[str(r)]=['%.13g'%z for z in d]
            fee+=d.sum()
        if fee<best:
            anchor=dict(choices=(pick-start).reshape(len(terms),-1).tolist(),
                        theta=['%.13g'%v for v in theta],dual=dual)
            best=fee
        if it in [0,4,12,steps-1]:print(name,it,val,best,file=sys.stderr,flush=True)
        res=minimize_scalar(lambda t:-evaluate((1-t)*theta+t*trial),bounds=(0,1),method='bounded')
        theta+=max(res.x,.1/(it+2))*(trial-theta)
    return anchor

if __name__=='__main__':
    data={}
    for name in sys.argv[1:]:
        data[name]=solve(name)
        print(name,check(name,data[name],full=True)['upper'],file=sys.stderr,flush=True)
    print(json.dumps(data,separators=(',',':')))
