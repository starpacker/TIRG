"""Floating search only. Certificates from directions.py do not use scipy."""
from directions import *
import numpy as np
from scipy.optimize import linprog, minimize_scalar
@cache
def mat(p):
    return np.array(cost(p),dtype=float).T.copy()
def solve(slot,Z):
    rows=terms(slot,Z)
    feats=sorted({z for _,v in rows for _,betas,_ in v for z in betas})
    idx={z:i for i,z in enumerate(feats)}
    fp={p:[i for z,i in idx.items() if z[0]==p] for p in ranks}
    matrices={}
    for p in ranks:
        G=np.zeros((len(fp[p]),3*M))
        for a,i in enumerate(fp[p]):
            _,l,h,g=feats[i]
            b=np.array(box(h,g),dtype=float)/float(one)
            for j in (range(3) if l<0 else [l]):G[a,M*j:M*(j+1)]=b
        matrices[p]=G
    theta=np.zeros(len(feats))
    for p,a in fp.items():
        if a:theta[a]=matrices[p].mean(axis=1)/np.max(mat(p).mean(axis=1))
    ix=[]
    A=[];b=[];slices=[]
    for k,v in rows:
        m=len(ix)
        for u,betas,r in v:
            a=np.zeros(len(idx))
            for z,t in betas.items():a[idx[z]]=float(t)
            A.append(a);b.append(float(u));ix.append(str(r))
        slices.append((m,len(ix)))
    A=np.array(A);b=np.array(b)
    def pick(v):return np.array([a+np.argmin(v[a:z]) for a,z in slices])
    def values(x):return b*np.exp(A@np.log(np.maximum(x,1.e-70)))
    def evaluate(x):v=values(x);return v[pick(v)].sum()
    best=np.inf
    steps=32
    for it in range(steps):
        full=values(theta)
        h=pick(full)
        v=full[h]
        val=v.sum()
        grad=(v@A[h])/np.maximum(theta,1.e-70)
        trial=np.zeros_like(theta)
        dual={}
        fee=val-grad@theta
        for p,a in fp.items():
            H=mat(p)
            q=matrices[p].T@grad[a]
            factor=1.e5/max(np.max(q),val)
            sol=linprog(-q*factor,A_ub=H,b_ub=np.ones(len(H)),method='highs-ds')
            assert sol.success,(p,sol.message,q.min(),q.max(),np.max(H))
            trial[a]=matrices[p]@sol.x
            d=np.maximum(-sol.ineqlin.marginals/factor,0)
            dual[p]=['%.13g'%z for z in d]
            fee+=d.sum()
        if fee<best:
            anchor=dict(r={''.join(map(str,key)):ix[j] for (key,_),j in zip(rows,h)},
                        th={str(z):'%.13g'%theta[i] for z,i in idx.items()},
                        dual={str(p):v for p,v in dual.items()})
            best=fee
        if it in [0,1,4,9,19,steps-1]:print(slot,Z,it,val,best,file=sys.stderr,flush=True)
        res=minimize_scalar(lambda t:-evaluate((1-t)*theta+t*trial),bounds=(0,1),method='bounded')
        theta+=max(res.x,.1/(it+2))*(trial-theta)
    return anchor

if __name__=='__main__':
    data={}
    for arg in sys.argv[1:]:
        i,j=int(arg[0]),int(arg[1:])
        data[arg]=solve(i,j)
        print(check(i,j,data[arg])['upper'],file=sys.stderr,flush=True)
    print(json.dumps(data,indent=1))
