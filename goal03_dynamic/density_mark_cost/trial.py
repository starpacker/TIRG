"""Deterministic estimate with an affine generator trial. Floating screening only."""
import sys,json
from pathlib import Path
here1=Path(__file__).resolve().parent
sys.path.insert(0,str(here1.parent/'density_mark'))
import static as st
from collections import Counter
from collections import defaultdict
from itertools import product
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from math import sqrt,factorial
from array import array
from functools import cache
q=st.q
z=st.z
m=st.m
nz=z.zero
@cache
def cut(h):
    return tuple(i for i in h if i!=nz),h.count(nz)
def rawdata(file=None):
    if file is None:
        N=st.Nodes(10)
        P=st.Propagate(N).all(st.inputs(N))
        _,W,S,R=st.interface(P)
        return W,S
    x=json.loads(Path(file).read_bytes())
    H=lambda a:tuple(st.modes[i]for i in bytes.fromhex(a))
    return {H(a):b for a,b in x['W']},{(st.modes[k],H(a)):w for k,a,w in x['S']}
@cache
def factors(j,e,a,c):
    l=j-e-a+c
    if j<e+a:return 0.,0
    return (sqrt(j*m)if e else 1.)*sqrt(st.falls(j-e,a)*st.falls(l,c)),l
def design(W,S,J):
    WS=sorted({cut(h)[0]for h in W})
    scale=np.sqrt([factorial(j)/m**j for j in range(J+1)])
    basis={}
    for col,h in enumerate(WS):
        weight=sqrt(st.nu(h)/z.canon(h)[1])
        r=sum(q(i)for i in h)
        for j in range(J+1):basis[h,j]=(col*(J+1)+j,scale[j]*weight,r+j*m)
    nc=len(basis)
    labels={}
    def index(d,h,b):
        return labels.setdefault((d,h,b),len(labels))*(J+4)
    def push(row,v):
        y=rhs
        y[row]=y.get(row,0.)+v
    rhs={}
    go=array('I');fr=array('I');mass=array('d')
    M=defaultdict(list);T=defaultdict(dict)
    x0=np.zeros(nc)
    for (i,h),w in S.items():
        u,j=cut(h)
        T[i,u][j]=w*scale[j]
    for h,w in W.items():
        u,j=cut(h)
        i,s,k=basis[u,j]
        push(index(1,u,0)+j,s*w)
        x0[i]=w*s
    for u in WS:
        slot=index(1,u,0)
        for j in range(J+1):
            if u or j:
                go.append(slot+j);fr.append(basis[u,j][0]);mass.append(-1.)
        for i,n in Counter(u).items():
            h=list(u);h.remove(i)
            # Canonical marked orbit need not retain its representative when the mark is removed.
            M[st.tagged(i,tuple(h))].append((u,n,0))
        M[nz,u].append((u,1,1))
    for i,h in M.keys()|T.keys():
        nH=sqrt(st.nu(h))
        raw=defaultdict(float)
        for P,V,h0 in st.sk(h):
            for a,c,d,Q,w in st.raw(i,P):
                if d<=1:
                    Y=tuple(sorted(V+Q));r,D=z.canon(Y)
                    den=sqrt(h0*(1+V.count(Q[0])if d else 1)/D)
                    b=0
                else:
                    r,D=z.canon(V)
                    den=sqrt(h0*st.falls(len(V)+d,d)/D)
                    b=Q
                raw[a,c,index(max(1,d),r,b)]+=nH*w*den
        base=[(j,u)for j,u in T[i,h].items()]
        trial=[[(basis[u,j][0],v/(basis[u,j][1]*basis[u,j][2])*scale[j],j,e)for j in range(e,J+1)] for u,v,e in M[i,h]]
        for (a,c,row),w in raw.items():
            for j,u in base:
                f,l=factors(j,0,a,c)
                if f:push(row+l,-u*f*w)
            for group in trial:
                for col,v,j,e in group:
                    f,l=factors(j,e,a,c)
                    if f:
                        go.append(row+l);fr.append(col);mass.append(v*f*w)
    nrow=len(labels)*(J+4)
    A=sp.coo_matrix((mass,(go,fr)),shape=(nrow,nc)).tocsr()
    A.sum_duplicates()
    b=np.zeros(nrow)
    for r,v in rhs.items():b[r]=v
    deg=np.empty(nrow,dtype=int)
    lam=np.zeros(nrow)
    groups=np.empty(nrow,dtype=int)
    for (d,h,t),i in labels.items():
        for j in range(J+4):
            r=i*(J+4)+j
            n=len(h)+(d if d>1 else 0)
            lam[r]=sum(q(i)for i in h)+j*m+(d*(m+9) if d>1 else 0)
            deg[r]=n+j
            groups[r]=3*(j+16*n)+d-1
    return A,b,x0,lam,deg,groups,labels
def screen(W,S,J=4,finalize=None):
    A,b,x,lam,deg,groups,labels=design(W,S,J)
    assert np.sum(lam==0)==1
    denom=np.maximum(lam,1)
    def blocks(v):
        return np.sqrt(np.bincount(groups,weights=v*v,minlength=16*16*3).reshape(-1,3))
    def stats(y):
        v=A@y+b
        val=float(v[lam==0][0])
        v[lam==0]=0
        B=blocks(v)
        rms=np.linalg.norm(B.sum(axis=1))
        return dict(center=val,rms=rms,old_fee=rms*.689263,rank9=np.linalg.norm(B[(np.arange(len(B))%16+np.arange(len(B))//16)>=9].sum(axis=1)),
                    parts=np.linalg.norm(B,axis=0).tolist(),
                    energy=np.linalg.norm(blocks(v/np.sqrt(denom)).sum(axis=1))*np.sqrt(66.10))
    base=stats(x)
    direct=stats(np.zeros_like(x))
    assert abs(base['rms']-4.495051932557018)<1e-6 and abs(base['center']-.269018903)<1e-6
    assert abs(direct['rms']-13.53970006)<1e-6
    print('basis',J,A.shape,A.nnz,base,flush=True,file=sys.stderr)
    def solve(w,x):
        w[lam==0]=0.
        G=A.T@sp.diags(w*w)
        rhs=-(G@b)
        def op(y):return G@(A@y)
        d=np.maximum(1e-12,np.array(G.multiply(A.T).sum(axis=1)).ravel())
        L=spl.LinearOperator((len(x),len(x)),matvec=op)
        pre=spl.LinearOperator(L.shape,matvec=lambda y:y/d)
        y,info=spl.cg(L,rhs,x0=x,M=pre,maxiter=100,rtol=2e-9)
        return y
    y=solve(np.ones_like(lam),x)
    first=stats(y)
    for i in range(3):
        a=blocks(A@y+b)
        w=np.sqrt(np.minimum(10,a.sum(axis=1)[:,None]/np.maximum(1e-9,a))).ravel()[groups]
        y=solve(np.maximum(.05,w),y)
    data=dict(maxY=J,nrow=A.shape[0],ncol=A.shape[1],nnz=A.nnz,base=base,direct=direct,first=first,last=stats(y))
    if finalize:data['sym']=finalize(A@y+b,labels,J)
    return data
if __name__=='__main__':
    W,S=rawdata(sys.argv[1]if len(sys.argv)>1 else None)
    ans=screen(W,S)
    print(json.dumps(ans,indent=1))
