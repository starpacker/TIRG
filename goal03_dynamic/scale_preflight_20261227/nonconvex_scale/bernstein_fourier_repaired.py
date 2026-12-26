"""Rotation-equivariant complex Fourier SOS: rational Gram in momentum blocks.
For real p,q, z_ij=p_i q_j. Group exact monomials p_-i p_k q_-j q_l.
"""
import numpy as np,time,sys,json
from scipy.linalg import eigh
from itertools import product
from math import lcm
from pathlib import Path
here=Path(__file__).resolve().parent
n=int(sys.argv[1]);C=int(sys.argv[2]);eps=float(sys.argv[3])if len(sys.argv)>3 else 1e-8
ks=list(range(-n,n+1));blocks=[];offset=[0];mon=[]
for s in range(-2*n,2*n+1):
    ix=[(i,j)for i,j in product(ks,repeat=2)if i+j==s];blocks.append(ix)
    for i,j in ix:
        for k,l in ix:
            mon.append((tuple(sorted((-i,k))),tuple(sorted((-j,l)))))
    offset.append(offset[-1]+len(ix)**2)
grp={p:i for i,p in enumerate(sorted(set(mon)))}
groups=np.array([grp[x]for x in mon]);cnt=np.bincount(groups);ng=len(cnt);den=lcm(*[int(c)for c in np.unique(cnt)])
target=np.concatenate([np.array([C-i*k for i,j in ix for k,l in ix])for ix in blocks]).astype(np.int64)
tg=np.bincount(groups,weights=target).astype(np.int64)
def aff(X):return X+((tg-np.bincount(groups,weights=X))/cnt)[groups]
def cone(Y):
    out=[];mn=1e99
    for ix,a,b in zip(blocks,offset[:-1],offset[1:]):
        k=len(ix);M=Y[a:b].reshape(k,k);v,U=eigh(M);mn=min(mn,v[0]);out.append(((U*np.maximum(v,eps))@U.T).ravel())
    return np.concatenate(out),mn
def mineig(A):
    return min(eigh(A[a:b].reshape(len(ix),len(ix)),eigvals_only=True)[0]for ix,a,b in zip(blocks,offset[:-1],offset[1:]))
X=target.astype(float);start=time.time()
for j in range(60000):
    A=aff(X);B=2*A-X;P,_=cone(B);X+=P-A
    if j%100==0:
        lo=mineig(A)
        if j%1000==0:print(n,C,j,lo,time.time()-start,flush=True)
        if lo>eps/2:break
else:print("using exact diagonal repair and Mahler absorption",flush=True)
# rounding symmetry exact. Symmetrize per block, then group correction.
scale=10**10
M=[]
for ix,a,b in zip(blocks,offset[:-1],offset[1:]):
    m=np.rint(A[a:b].reshape(len(ix),len(ix))*scale).astype(np.int64)
    m=(m+m.T)//2;M.extend(m.ravel())
M=np.array(M,dtype=np.int64);gs=np.array([sum(int(x)for x in M[groups==g])for g in range(ng)],dtype=object)
I=[int(den*int(m)+(int(tg[g])*scale*den-den*gs[g])//int(cnt[g]))for m,g in zip(M,groups)]
assert all(sum(I[i]for i in np.flatnonzero(groups==g))==int(tg[g])*scale*den for g in range(ng))
# A strictly positive diagonal repair is absorbed by exact product lower bound.
from fractions import Fraction
from math import comb,ceil
denom=scale*den
repair=max(0,int(ceil((-mineig(np.array(I,dtype=float)/denom)+1e-7)*denom)))
# use exact PSD check below; repair computed from float is not itself a certificate.
for ix,a,b in zip(blocks,offset[:-1],offset[1:]):
    k=len(ix)
    for j in range(k):I[a+j*k+j]+=repair
absorb=Fraction(repair,denom)*comb(4*n,2*n)**2
positive=0;out=[]
for ix,a,b in zip(blocks,offset[:-1],offset[1:]):
    k=len(ix);mat=[I[a+i*k:a+(i+1)*k]for i in range(k)]
    assert all(mat[i][j]==mat[j][i]for i in range(k)for j in range(k))
    A0=[r.copy()for r in mat];d=1
    for j in range(k):
        assert A0[j][j]>0,(ix,j,A0[j][j]);positive+=1
        for i in range(j+1,k):
            for l in range(j+1,k):
                a0=A0[i][l]*A0[j][j]-A0[i][j]*A0[j][l];assert a0%d==0;A0[i][l]=a0//d
        d=A0[j][j]
    out.append(dict(s=sum(ix[0]),indices=ix,matrix=mat))
res=dict(degree=n,Ctheta2=C,repair=repair,effective_Ctheta2=str(Fraction(C)+absorb),denominator=scale*den,blocks=out,positive_pivots=positive,coefficient_identities=ng)
(here/f'bernstein_fourier_{n}_{C}.json').write_text(json.dumps(res,separators=(',',':'))+'\n')
print("CERTIFIED",n,C,"repair",repair,"effective",float(Fraction(C)+absorb),positive,ng,"elapsed",time.time()-start,flush=True)
