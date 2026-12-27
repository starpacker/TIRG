"""Wick covariance of spatially averaged reference dual Poisson residual.
Exact algebraic representation, floating arithmetic screen before outward certificate."""
from quartic_joint_first_error_operator import *
from quartic_mixed_physical_response import Cpass
from scipy.sparse import csr_matrix
from math import prod,factorial
from functools import lru_cache
def run3(mass=1.75):
    t=time.time();ws,A,rot,L=run();n=len(ws);qq=K+mass;dV=1/qq-1/q
    index={};measures=[];I=[];J=[];V=[];cache={}
    @lru_cache(maxsize=200000)
    def change(w):
        if not w:return (((),1.),)
        i=w[0];r=w[1:];a=defaultdict(float)
        for z,v in change(r):a[(i,)+z]+=v
        for j,k in enumerate(r):
            if k+i==N-1:
                for z,v in change(r[:j]+r[j+1:]):a[z]+=dV[i]*v
        return tuple(a.items())
    # Canonicalize each equal-length block by 48 rotations with compact integer encoding.
    def canon(W):
        rank=len(W[0]);W=np.asarray(W,int);Z=np.sort(rot[:,W],axis=-1)
        e=Z@(np.int64(N)**np.arange(rank-1,-1,-1,dtype=np.int64));e.sort(axis=0)
        return e[0],1+np.sum(e[1:]!=e[:-1],axis=0)
    for j,w in enumerate(ws):
        p=defaultdict(float)
        for u,v in Cpass(w,7):
            for z,r in change(u):p[z]+=v*r/sum(q[k]for k in w)
        col=defaultdict(float)
        for rank in [1,3,5,7]:
            ww=[a for a in p if len(a)==rank and abs(p[a])>1e-25]
            for k in range(0,len(ww),512):
                block=ww[k:k+512];codes,multi=canon(block)
                for u,cd,m in zip(block,codes,multi):
                    k0=(rank,int(cd))
                    if k0 not in index:
                        index[k0]=len(index);measures.append(prod(1/qq[k]for k in u)*prod(factorial(a)for a in Counter(u).values())/m)
                    col[index[k0]]+=p[u]
        for i,v in col.items():I.append(i);J.append(j);V.append(v)
        if j%25==0:print('dual orbit',j+1,n,'output',len(index),'elapsed',time.time()-t,flush=True)
    T=csr_matrix((np.array(V)*np.sqrt(np.array(measures)[I]),(I,J)),shape=(len(index),n));B=(T.T@T).toarray();W=A@L;C=W.T@B@W
    eigen=np.linalg.eigvalsh((C+C.T)/2);hs=float(np.sqrt(np.trace(C)));op=float(np.sqrt(max(eigen[-1],0)))
    out=dict(scope='Gaussian comparison covariance exact Wick algebra, floating arithmetic not certified',mass=mass,input_words=n,output_orbits=len(index),nnz=T.nnz,gaussian_operator_norm=op,gaussian_HS_norm=hs,comparison_factor=3.116814 if mass==1.75 else None,conditional_mu_fee=.508*np.sqrt(3.116814)*op if mass==1.75 else None,elapsed=time.time()-t)
    (here/'quartic_joint_dual_gaussian_norm.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/'quartic_joint_dual_covariance.npz',B=B,A=A,whitening=L,C=C);print(out,flush=True)
    from scipy.sparse import save_npz
    save_npz(here/'quartic_joint_dual_orbit_sparse.npz',T)
    np.savez_compressed(here/'quartic_joint_dual_orbit_index.npz',codes=np.array(list(index),dtype=np.int64))
    return T,index,A,L
if __name__=='__main__':run3()
