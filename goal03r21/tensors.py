"""Sparse Hermite maps of the whitened third and fourth derivatives."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.sparse import csr_matrix,tril
from itertools import combinations
from math import factorial,comb,prod,isqrt
from collections import Counter
from fractions import Fraction as F
from time import perf_counter
import deriv as d

q=np.array(d.q,float)
center=np.eye(123)[61]*float(d.b)
rows,cols=np.triu_indices(123)
off=124
size=off+len(rows)
key=np.zeros((123,123),int)
key[rows,cols]=np.arange(off,size)
pair_mean=(rows+cols==122)/q[rows]
core=np.r_[1.,np.zeros(size-1,dtype=complex)]


def source():
    blocks=list(d.raw())
    den=[None]*3+[d.D,1,1]
    out={}
    for n in (3,4,5):
        a=Counter()
        for j,c in enumerate((100,84,-61)):
            for t,x in blocks[j][n].items():
                a[t]+=x*c
        out[n]=a,100*24*d.unit*den[n]
    return out


def projection(Y,n):
    I,J,V=[],[],[]
    for m in range(n,6):
        entries,den=Y[m]
        A=np.array(list(entries),np.int32)
        C=np.array([a/den for a in entries.values()])
        for b in combinations(range(m),m-n):
            z=A[:,[t for t in range(m) if t not in b]]
            j=np.zeros(len(C),np.int32) if not b else (
                1+A[:,b[0]] if len(b)==1 else key[A[:,b[0]],A[:,b[1]]])
            # Multiplicity factorial divided by n! is the reciprocal
            # of the number of ordered versions of this sorted row.
            w=np.ones(len(C))
            for t in range(1,n):
                w*=1+(z[:,t,None]==z[:,:t]).sum(1)
            I.append(z@(123**np.arange(n,dtype=np.int32)))
            J.append(j)
            V.append(C*np.sqrt(w/(factorial(n)*q[z].prod(1))))
    keys,i=np.unique(np.concatenate(I),return_inverse=True)
    M=csr_matrix((np.concatenate(V),(i.ravel(),np.concatenate(J))),
                 shape=(len(keys),size if n==3 else off))
    M.eliminate_zeros()
    return M,keys


def inputs(x):
    z=x-center
    a=core.copy()
    a[1:off]=z
    a[off:]=z[rows]*z[cols]-pair_mean
    return a


def compress(G):
    m=np.array(d.code)
    total=np.r_[0,m,m[rows]+m[cols]][:G.shape[0]]
    x,y=G.nonzero()
    assert (total[x]==total[y]).all()
    ids=np.flatnonzero(total>=0)
    B=G[ids][:,ids]
    B=B.multiply(np.where(total[ids]>0,2.,1.)[:,None]).tocsr()
    T=(tril(B,format='csr')+tril(B,k=-1,format='csr')).astype(complex)
    T.sort_indices()
    return T,ids


def prepare(verbose=False):
    blocks=source()
    A,_=projection(blocks,3)
    B,_=projection(blocks,4)
    G=(A.T@A).tocsr().astype(complex)
    H=(B.T@B).tocsr().astype(complex)
    G.eliminate_zeros()
    H.eliminate_zeros()
    if verbose:
        print("map shapes and nnz, Gram nnz",A.shape,A.nnz,G.nnz,B.shape,B.nnz,H.nnz)
    T,ids=compress(G)
    W,ids4=compress(H)
    j=np.nonzero((ids>=1)&(ids<off))[0]
    assert (j==np.arange(1,1+len(j))).all()
    pair=ids[1+len(j):]-off
    left,right=rows[pair],cols[pair]
    mid=pair_mean[pair]
    assert (ids[:len(ids4)]==ids4).all()
    head=ids4[1:]-1
    if verbose:
        print('compressed',T.shape,T.nnz,W.shape,W.nnz)
    def evaluate(x):
        z=x-center
        a=np.empty(len(ids),complex)
        a[0]=1.
        a[1:len(ids4)]=z[head]
        a[len(ids4):]=z[left]*z[right]-mid
        b=a[:len(ids4)]
        return (np.sqrt(np.vdot(a,T@a).real),np.sqrt(np.vdot(b,W@b).real))
    return evaluate


def fifth(blocks=None,count=2):
    if blocks is None:
        blocks=source()
    a,den=blocks[5]
    z=Counter()
    for t,x in a.items():
        mult=1 if len(set(t))==5 else prod(factorial(m) for m in Counter(t).values())
        wt=x*x*mult*prod(d.inv[i] for i in t)
        modes=[d.code[i] for i in t]
        for t0 in combinations(modes,count):
            z[sum(t0)]+=wt
    norm=den**2*d.D**5*factorial(5)*comb(5,count)
    peak=F(max(z.values()),norm)
    return F(isqrt(int(peak*10**36))+1,10**18)


def block_bound(blocks=None):
    """Upper spectral price by momentum. Integer endpoints at 2^-32."""
    if blocks is None:
        blocks=source()
    entries,den=blocks[5]
    ind=[];col=[];vals=[]
    scale=2**32
    base=(factorial(5)*den)**2*d.D**5
    keys=np.zeros((123,123),np.int32)
    keys[rows,cols]=np.arange(len(rows))
    for t,x in entries.items():
        if not x:
            continue
        mult=1 if len(set(t))==5 else prod(factorial(m) for m in Counter(t).values())
        coeff=(x*mult*scale)**2*prod(d.inv[j] for j in t)
        cached={}
        for a,b in combinations(range(5),2):
            # Pick the lexicographically earliest occurrences of each repeated leg.
            if (a and t[a-1]==t[a]) or (b>a+1 and t[b-1]==t[b]):
                continue
            r,s,u=t[:a]+t[a+1:b]+t[b+1:]
            n=(1 if t[a]==t[b] else 2)*(1 if r==u else 3 if r==s or s==u else 6)
            if n not in cached:
                sign=1 if x>0 else -1
                cached[n]=sign*isqrt((coeff*n)//base)
            ind.append(int(keys[t[a],t[b]]))
            col.append(r+123*s+15129*u)
            vals.append(cached[n])
    assert sum((abs(x)+1)**2 for x in vals)*62*10000 < 2**63
    M=csr_matrix((np.array(vals,np.int64),(ind,col)),shape=(len(rows),123**3))
    assert M.nnz==len(vals)
    P=M.copy()
    P.data[:]=1
    W=abs(M)@P.T
    G=(abs(M@M.T)+W+W.T+P@P.T).tocsr()
    m=np.array(d.code)
    p=m[rows]+m[cols]
    assert max(Counter(p).values())<=62
    i,j=G.nonzero()
    assert (p[i]==p[j]).all()
    pp,inv=np.unique(p,return_inverse=True)
    inv=inv.ravel()
    # A floating proposal only. The final inequality is checked in integers.
    fl=G.astype(float)
    v=np.ones(len(p))
    for _ in range(20):
        y=fl@v
        hi=np.zeros(len(pp))
        np.maximum.at(hi,inv,y)
        v=y/np.maximum(1.,hi[inv])
    weights=np.clip(np.rint(10000*v),1,10000).astype(np.int64)
    ratios=(G@weights+weights-1)//weights
    bins=np.zeros(len(pp),np.int64)
    np.maximum.at(bins,inv,ratios)
    return bins[inv],scale


def fourth_constant(blocks):
    a,den=blocks[4]
    heads=Counter()
    for t,x in a.items():
        if not x:
            continue
        mult=prod(factorial(m) for m in Counter(t).values())
        wt=x*x*mult*prod(d.inv[i] for i in t)
        for i in t:
            heads[i]+=wt
    return F(max(heads.values()),4*factorial(4)*den**2*d.D**4)


def rates(blocks=None,verbose=False):
    """Return uniform fifth Schur bound and pointwise fourth operator bound."""
    if blocks is None:
        blocks=source()
    y,scale=block_bound(blocks)
    A=F(isqrt(int(y.max())*10**36//(scale*scale))+1,10**18)
    C=F(isqrt(int(fourth_constant(blocks)*10**36))+1,10**18)
    T=np.zeros((123,123))
    T[rows,cols]=y.astype(float)/scale**2
    T[cols,rows]=T[rows,cols]
    T*=q[None,:]
    if verbose:
        print("operator bounds fifth, fourth at center",float(A),float(C))
    def bound(x):
        return float(C)+5*np.sqrt(np.max(T@(np.abs(x-center)**2)))
    return A,bound


def draw(rng):
    z=rng.normal(size=123)
    x=(z[:61]+1j*z[62:])/np.sqrt(2.)
    return np.r_[x,z[61],x[::-1].conj()]/np.sqrt(q)+center


def check(evaluate):
    """Compare to independent Hessian directional contractions and Wick isometry."""
    from hess import evaluate as hessian
    blocks=source()
    _,_,moments=d.stats()
    fifth2=fifth(blocks)
    fifth1=fifth(blocks,count=1)
    A,b4=rates(blocks,True)
    assert A<=F(".00002729") and fifth1<=F(".000063916")
    assert A<=fifth2
    assert fourth_constant(blocks)<F(".000111547")**2
    print("fifth HS blocks 1+4, 2+3",float(fifth1),float(fifth2))
    rng=np.random.default_rng(174237)
    x=draw(rng)
    v=draw(rng)-center
    vx=np.sqrt(q)*v
    a=inputs(x)
    hv=[hessian(x+i*v)[2] for i in (-2,-1,0,1,2)]
    ref=[(hv[0]-8*hv[1]+8*hv[3]-hv[4])/12,(hv[3]+hv[1])/2-hv[2]]
    vals=evaluate(x)
    for n in (3,4):
        M,K=projection(blocks,n)
        V=np.r_[1.,1/q,(1.+(rows==cols))/(q[rows]*q[cols])][:M.shape[1]]
        moment=M.multiply(M).sum(0).A1@V
        target=float(moments[n])/factorial(n)**2
        assert abs(moment-target)<1e-15
        c=M@a[:M.shape[1]]
        assert abs(np.linalg.norm(c)-vals[n-3])<1e-14
        ids=K[:,None]//123**np.arange(n)%123
        mult=np.ones(len(K))
        for j in range(1,n):
            mult*=1+(ids[:,j,None]==ids[:,:j]).sum(1)
        coeff=c*np.sqrt(factorial(n)/mult)
        # Coefficient of t^(n-2) in H(x+t*v), in whitened coordinates.
        Y=np.zeros((123,123),complex)
        for i,j in combinations(range(n),2):
            r,s=ids[:,i],ids[:,j]
            val=coeff*np.prod(vx[ids[:,[l for l in range(n) if l not in (i,j)]]],axis=1)
            np.add.at(Y,(122-r,s),val)
            np.add.at(Y,(122-s,r),val)
        error=np.linalg.norm(Y-ref[n-3])
        print("order, Gaussian square, directional discrepancy",n,moment,error)
        assert error<1.e-12
    print("point values",*vals,"fourth directional upper",b4(x))


if __name__=='__main__':
    t=perf_counter()
    evaluate=prepare(True)
    print("prepare seconds",perf_counter()-t)
    check(evaluate)
    rng=np.random.default_rng(94372)
    t=perf_counter()
    out=np.array([evaluate(draw(rng)) for _ in range(1000)])
    print("ms/node",perf_counter()-t)
    print("RMS",np.sqrt((out*out).mean(0)))
