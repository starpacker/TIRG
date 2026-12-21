"""Static antisymmetric generator response of the fixed resonant A quartet."""
from pathlib import Path
from collections import Counter
from itertools import combinations
from math import prod
import sys,json,numpy as np
project=Path(__file__).resolve().parent
sys.path.insert(0,str(project.parent/'density_patch'))
import staged_transfer as st
from staged_transfer import c,F,grid
modes=((1,0,0),(1,2,0),(-1,-1,0))
L=bytes(c.id0[t]for t in modes)
I=L+L[-1:]
def endpoint(a):
    p=I[a];U=I[:a]+I[a+1:]
    out=Counter({c.canon(I):-c.q[p]*(c.B//500)})
    for b in range(4):
        for where in combinations(range(3),b):
            A=c.without(U,where)
            C=bytes(U[j]for j in where)
            for k in range(4-b):
                for s,y in c.vertex(p,C,k):out[c.canon(A+s)]+=y
    return out
def sources():
    A,C,D=map(endpoint,range(3))
    v=Counter()
    for f in [A,C,D,D]:v.update(f)
    assert v==c.column(c.canon(I))
    total=c.rate(I)
    for j,P in enumerate([A,C,D]):
        yield {h:float(F(x*total-v[h]*c.q[I[j]],c.B*total))*1e6 for h,x in ((h,P[h])for h in v)}
def solve(M):
    mat=st.r.csc_matrix((np.array([x/c.B for x in M.table])[M.codes],M.inds,M.ptr),shape=(len(M.cols),len(M.cols)-1))
    w=np.array([mass(h)**.5 for h in M.cols[1:]])
    q=np.array([c.rate(h)/500. for h in M.cols[1:]])
    H=(-mat[1:]).multiply(w[:,None]).multiply((1/(w*q))[None,:]).tocsr()
    def trial(P):
        b=np.array([P.get(h,0.)for h in M.cols[1:]])
        y,info=st.r.gmres(H,w*b,rtol=1e-12,atol=0.,restart=25,maxiter=10)
        assert info==0
        v=y/(w*q)
        mean=P.get(b'',0.)+(mat@v)[0]
        return mean,v
    return trial
def mass(h):return c.mul(h)*500**len(h)/(c.orbit(h)*prod(c.q[i]for i in h))
def quick():
    M=st.Matrix();trial=solve(M)
    res={}
    for i,P in zip('acd',sources()):
        mean,v=trial(P)
        norms={n:sum(x*x*mass(h)/(c.rate(h)/500)for h,x in P.items()if len(h)==n)**.5 for n in range(1,7)}
        res[i]=dict(mean=mean,negative=norms,words=len(P))
    assert abs(res['a']['mean']+res['c']['mean']+2*res['d']['mean'])<1e-6
    return res
if __name__=='__main__':print(json.dumps(quick(),indent=1))
