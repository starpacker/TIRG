"""Group-wise upper prices. Groups may be adaptively refined without changing any test."""
from solver import *
import time
from concurrent.futures import ThreadPoolExecutor
from functools import partial
n=352*512
legacy=bool(os.getenv("TIRG22_LEGACY"))
def resources():
    X=np.load(home/'static.npy')
    Y=np.load(home/'sharp.npy')
    assert X.shape==(n,29) and Y.shape==(n,3)
    assert np.isfinite(X).all() and np.isfinite(Y).all()
    if legacy:return X,Y
    return X,np.column_stack([Y,np.load(home/"high.npy")])

def split(U,idx):
    # recursive split by greatest weighted span on the current subset
    if len(idx)==1:return [idx]
    y=U[idx]
    k=np.argmax(np.ptp(y,axis=0))
    m=len(y)//2
    z=idx[np.argpartition(y[:,k],m)]
    return [z[:m],z[m:]]
def enclose(U,ids):
    x=U[ids]
    assert len(ids)>0
    return np.r_[x[:,:12].max(0),x[:,12:15].min(0),x[:,15:].max(0)]
def rank(X,S,a,j,budget=1850,depth=10):
    start=time.perf_counter()
    U=values(X,j/8,S)
    # scaling below only determines speed of partitioning
    W=U*np.array([2,15,22,30,10,30,2,.7,1,1,.25,0,.6,.6,2,.2,.5])
    if legacy:W=W[:,:15]
    inds=[np.arange(len(U))]
    for _ in range(6):
        inds=[x for u in inds for x in split(W,u)]
    old=np.full(len(inds),np.inf)
    work=0
    while True:
        missing=np.flatnonzero(~np.isfinite(old))
        count=np.array([len(s) for s in inds])
        A=np.array([enclose(U,inds[k]) for k in missing])
        if len(A):
            b=solve(A,a,int(j==49),depth)
            assert np.isfinite(b).all()
            old[missing]=np.minimum(b,parent if work else np.inf)
            work+=len(A)
        if work>=budget:break
        top=np.argsort(-old)
        sel=top[(count[top]>1)&(np.cumsum(count[top]==1)<65)][:32]
        if len(sel)==0:break
        mark=np.ones(len(inds),bool)
        mark[sel]=False
        parent=np.repeat(old[sel],2)
        inds=[v for i,v in enumerate(inds) if mark[i]]+[x for i in sel for x in split(W,inds[i])]
        old=np.r_[old[mark],np.full(len(parent),np.inf)]
    assert count.sum()==len(U)
    v=-np.partition(-np.repeat(old,count),sup.ranks)[sup.ranks]
    print('rank',a,j,v,work,time.perf_counter()-start,flush=True)
    return v
def calc(X,S,a,j,budget,depth):
    return rank(X,S,a,j,budget,depth)
def run(a,threads,budget=1850,depth=10):
    X,S=resources()
    out=home/('strong.npz' if a==1 else 'quarter.npz')
    if legacy:out=home/("main.npz" if a==1 else "partial.npz")
    which=[49]+list(range(1,49))
    U=values(X,0,S)
    start=time.perf_counter()
    with ThreadPoolExecutor(threads) as pool:
        def block(V):
            y=solve(V,a,0,7,2.)
            ix=y>.01
            if ix.any():
                y[ix]=np.minimum(y[ix],solve(V[ix],a,0,12,2.))
            return y
        y=np.concatenate(list(pool.map(block,np.array_split(U,256))))
        np.save(dest/('tirg22cap'+str(a)+'.npy'),y)
        print('cap',a,y.mean(),np.mean(y*y),y.max(),(y==2).sum(),time.perf_counter()-start,flush=True)
        v=np.stack(list(pool.map(partial(calc,X,S,a,budget=budget,depth=depth),which)))
    r=v[np.argsort(which)]
    print('total seconds',time.perf_counter()-start,flush=True)
    if out.exists():
        old=np.load(out)
        y=np.minimum(y,old['cap'])
        r=np.minimum(r,old['rank'])
    np.savez(out,cap=y,rank=r)
if __name__=='__main__':run(*[f(v) for f,v in zip((float,int,int,int),sys.argv[1:])])
