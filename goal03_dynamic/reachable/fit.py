"""Numerical *proposal* only. Restore static coefficients and verify targets with exact arithmetic."""
from combine import *
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu,lsmr,LinearOperator
from array import array
from tempfile import TemporaryDirectory
from time import perf_counter
from math import sqrt
t0=perf_counter()
def log(*x):print(round(perf_counter()-t0,2),*x,file=sys.stderr,flush=True)

def build(n,upper,cols,scales,covector=None):
    raw=exposure.raw_terms(n,n-6)
    for (w,i),(a,b) in ret.raw_terms(n,n-6).items():put(raw,w,i,floor(S*a),ceil(S*b))
    log('carrier',n,len(raw))
    ids={}
    ca=lru_cache(None)(canonical)
    offset={}
    def indices(w,v):
        c,gs=ca(w)
        if c not in offset:
            offset[c]=len(ids)
            for i in sorted(set(c)):ids[c,i]=len(ids)
        return (ids[c,A[v]] for A in gs)
    x=Counter()
    for w,row in raw.items():
        for v,(a,b) in row.items():
            for r in indices(w,v):x[r]+=float((a+b)/(2*S*48))*1e6
    del raw
    A,B,C=array('i'),array('i'),array('d')
    @lru_cache(None)
    def terms(tag,v,u):
        order=n-len(tag)
        need=max(0,n-6-tag.count(61))
        if need>order:return ()
        if need==order:
            if u!=61:return ()
            vals=[((61,)*order,F(-1,6) if order==3 else F('-.412'))]
        else:vals=split(order,u,need)
        out=Counter()
        for word,z in vals:
            w=tuple(sorted(tag+word))
            for r in indices(w,v):out[r]+=float(z)/48
        return tuple(out.items())
    for k,(i,j,r,M) in enumerate(cols):
        if n==8 and len(M)==2:continue
        row=Counter()
        for t,a,b in ((r,i,j),(i,j,r),(j,r,i)):
            for u,v,sign in ((a,b,-1),(b,a,1)):
                tag=tuple(sorted(M+(t,v)))
                for h,z in terms(tag,v,u):row[h]+=z*sign*float(q[t])
        for h,z in row.items():
            if z:
                A.append(h)
                B.append(k)
                C.append(z*scales[k])
    ca.cache_clear()
    terms.cache_clear()
    P=sp.coo_matrix((C,(A,B)),shape=(len(ids),len(cols))).tocsr()
    A,B,C=array('i'),array('i'),array('d')
    for w in offset:
        d=Counter(w)
        Q=sum(q[i] for i in w)
        scale=F(orbit(w)[1]*prod(factorial(k) for k in d.values()))/prod(q[i] for i in w)
        for i in d:
            for j in d:
                A.append(ids[w,i])
                B.append(ids[w,j])
                C.append(sqrt(float(scale*q[i]/d[i]))*((i==j)-float(d[i]*q[j]/Q)))
    L=sp.coo_matrix((C,(A,B)),shape=(len(ids),len(ids))).tocsr()
    if covector is not None:
        a=L.T@covector
        return [(w,i,float(a[k])) for (w,i),k in ids.items()]
    R=L@P
    y=L@np.array([x[i] for i in range(len(ids))])
    log('matrix',n,len(offset),R.shape,R.nnz,np.linalg.norm(y))
    return R,y

def matrices():
    val,upper,_=runlift()
    cols=[t for k in (5,6) for t in upper[k]]
    scales=np.array([1/sqrt(float(weight(t))) for t in cols])
    c0=np.array([float(sum(v)/2) for k in (5,6) for v in upper[k].values()])*1e6/scales
    T,U,V=array('i'),array('i'),array('d')
    ids={}
    for a,t in enumerate(cols):
        for w,c in image(*t).items():
            if len(w)<4:continue
            T.append(ids.setdefault(w,len(ids)))
            U.append(a)
            V.append(float(c)*scales[a])
    A=sp.coo_matrix((V,(T,U)),shape=(len(ids),len(cols))).tocsr()
    R8,y8=build(8,upper,cols,scales)
    R7,y7=build(7,upper,cols,scales)
    R=sp.vstack([R8,R7],format='csr')
    y=np.r_[y8,y7]
    n8=len(y8)
    for idx,n in enumerate((8,7)):
        sl=slice(0,n8) if idx==0 else slice(n8,None)
        ref=json.loads((here/'combine.json').read_bytes())['blocks'][str(n)]
        for name,r in [('joint',y+R@c0),('negative_gauge',R@c0),('ungauged',y)]:
            assert abs(np.linalg.norm(r[sl])-float(ref[name][0])*1e6)<1e-8
    return A,R,y,c0,scales,n8,len(upper[5])
def save(p):
    A,R,y,c0,sc,n8,n5=matrices()
    sp.save_npz(p/'static.npz',A)
    sp.save_npz(p/'response.npz',R)
    np.savez(p/'data.npz',y=y,c0=c0,sc=sc,n8=n8,n5=n5)
def propose(p,write=False):
    A=sp.load_npz(p/'static.npz')
    R=sp.load_npz(p/'response.npz')
    with np.load(p/'data.npz') as f:
        y,c0,sc,n8,n5=(f[k] for k in ('y','c0','sc','n8','n5'))
    fac=splu((A@A.T).tocsc())
    def proj(x):
        return x-A.T@fac.solve(A@x)
    lin=LinearOperator(R.shape,matvec=lambda x:R@proj(x),rmatvec=lambda z:proj(R.T@z),dtype=float)
    log('seed',np.linalg.norm(y+R@c0),np.linalg.norm(c0))
    info=[]
    for eps in [.01,.001,.0001]:
        sol,flag,it,*_=lsmr(lin,-(y+R@c0),damp=eps,atol=1e-10,btol=1e-10,maxiter=900)
        c=c0+proj(sol)
        z=y+R@c
        row=dict(damp=eps,iterations=int(it),proposed_norms=[float(np.linalg.norm(k)) for k in
            (c,z[:n8],z[n8:],z,A@(c-c0))])
        log(row)
        info.append(row)
        if write and eps==.001:
            coeff=[round(float(v)*1e-6*GRID) for v in c*sc]
            text=json.dumps({5:coeff[:int(n5)],6:coeff[int(n5):]},separators=(',',':'))
            (here/'fit.json.gz').write_bytes(gzip.compress(text.encode(),mtime=0))
    return info
if __name__=='__main__':
    if '--cache' in sys.argv:
        p=Path(sys.argv[sys.argv.index('--cache')+1])
        if '--build' in sys.argv:save(p)
        r=propose(p,'--write' in sys.argv)
    else:
        with TemporaryDirectory() as folder:
            save(Path(folder))
            r=propose(Path(folder),'--write' in sys.argv)
    print(json.dumps(r,indent=2))
