"""Diagnostics for stationary correction using the 1582 common preimages. No physical data."""
from pathlib import Path
import sys,os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_top'))
import roots as src
from roots import qk as q,F,Counter,json,prod,gzip,cache
import numpy as np
from scipy.sparse import csr_matrix
from scipy.linalg import solve
from contextlib import ExitStack
import struct,zlib,tempfile
assert __debug__
def lift(B):
    return q.canon(B+bytes([q.ix[-sum(q.w[i] for i in B)]]))
def setup():
    stems=set(B for B,t,l,u in src.load_terms(7))
    cols=sorted({lift(B) for B in stems},key=lambda H:(len(H),H))
    assert Counter(map(len,cols))=={5:70,6:1512}
    counts={}
    for j,H in enumerate(cols):
        for B,n in Counter(q.canon(H[:i]+H[i+1:]) for i in range(len(H))).items():
            assert B not in counts and lift(B)==H
            counts[B]=j,n
    assert counts.keys()==stems
    return cols,counts

def highest(N,cols,stems):
    # Each line is H, index of parent, L component, T_h component in units of 1e-6.
    for B,t,l,u in src.load_terms(N):
        j,n=stems[B]
        r=N-len(B)
        target=-sum(q.w[i] for i in B)
        d=(l+u)/(2*10**49)
        if r==2:
            b=(t-q.q[q.ix[target]]-1487-20600)/50000
        else:
            assert r==3
            b=-1/6
        b*=n
        for U,m in src.suffix(target,r)[t]:
            yield q.canon(B+U),j,b*m,d*m

def sixth(cols,stems):
    with gzip.open(base.parent/'density_six'/'words6.json.gz','rt') as fp:
        for yes,H,l,r in json.load(fp):
            yield bytes.fromhex(H),len(cols),0,(float(l)+float(r))*5e5
    lin=float(q.S.lin)
    for B,(j,n) in stems.items():
        k=-sum(q.w[i] for i in B)
        x=q.ix[k]
        if len(B)==4:
            for U,m in q.replacement(k,2):
                b=(q.rate(U)-q.q[x]-1487-20600)/50000
                yield q.canon(B+U),j,n*m*b,0
        else:
            assert len(B)==5
            # Each derivative slot pays -q_x plus the linear drift and all
            # single contractions from cubic drift.
            yield cols[j],j,n*(lin-q.q[x]/500),0
            for i,l in Counter(B).items():
                A=B.replace(bytes([i]),b'',1)
                w=-250*n*l/q.q[i]
                for U,m in q.replacement(k+q.w[i],2):
                    yield q.canon(A+U),j,w*m,0

def weight(H):
    return (q.mul(H)*500**(len(H)+1)/(q.orbit(H)*prod(q.q[x] for x in H)*q.rate(H)))**.5

def gram(N,cols,stems,old):
    dim=len(cols)+2
    gram=np.zeros((dim,dim))
    row=struct.Struct('=8sHdd')
    nb=128
    with ExitStack() as stack:
        files=[stack.enter_context(tempfile.TemporaryFile(buffering=65536))for i in range(nb)]
        it=highest(N,cols,stems) if N>6 else sixth(cols,stems)
        hits=0
        for H,j,b,d in it:
            files[zlib.crc32(H)%nb].write(row.pack(H,j,b,d))
            hits+=1
        print('contributions',N,hits,file=sys.stderr,flush=True)
        rows=0
        found=set()
        for fp in files:
            fp.seek(0)
            buf=fp.read()
            size=len(buf)//row.size
            ids={}
            mass=[]
            t=np.zeros(size)
            ind=np.empty(size,np.int32)
            ri=np.empty(size,np.int32)
            dat=np.empty(size)
            n=0
            for x,j,b,d in row.iter_unpack(buf):
                H=x[:N]
                i=ids.get(H)
                if i is None:
                    i=ids[H]=len(ids)
                    mass.append(weight(H))
                if b:
                    ind[n]=j
                    ri[n]=i
                    dat[n]=b*mass[i]
                    n+=1
                t[i]+=d
            lim=len(ids)
            rows+=lim
            ii=np.arange(lim,dtype=np.int32)
            new=np.ones(lim,dtype=bool)
            for h in old:
                if h in ids:
                    found.add(h)
                    new[ids[h]]=False
            dv=t[:lim]*np.asarray(mass)
            X=csr_matrix((np.concatenate((dat[:n],dv,dv[new])),
                (np.concatenate((ri[:n],ii,ii[new])),
                 np.concatenate((ind[:n],np.full(lim,dim-2,np.int32),np.full(new.sum(),dim-1,np.int32))))),
                    shape=(lim,dim))
            W=(X.T@X).tocoo()
            gram[W.row,W.col]+=W.data
            del X,W
    assert found=={H for H in old if len(H)==N}
    assert rows=={6:79289,7:133945,8:1840096}[N]
    print('rows',N,rows,'source',np.sqrt(np.diag(gram)[-2:]),file=sys.stderr,flush=True)
    return gram

def optimize(G,ns,j):
    M=sum(G[n] for n in ns)
    idx=np.flatnonzero(np.diag(M)[:-2])
    z=np.zeros(M.shape[0])
    z[j]=1
    d=np.diag(M)[idx]**.5
    C=M[np.ix_(idx,idx)]/d[:,None]/d[None,:]
    z[idx]=solve(C,-M[idx,j]/d,assume_a='pos')/d
    return z
def project(G,ns,j):
    z=optimize(G,ns,j)
    return dict(fit=ns,input=float(sum(G[n][j,j] for n in ns)**.5),
        residual=float(sum(z@G[n]@z for n in ns)**.5),
        by_degree={n:float((z@G[n]@z)**.5)for n in G},
        max_coefficient=float(max(abs(z[:-2]))))
def run():
    cols,stems=setup()
    old=q.assemble_input()[1]
    G={}
    for n in (7,8,6):
        G[n]=gram(n,cols,stems,old)
        print('joint diagnostic',project(G,list(G),-2),file=sys.stderr,flush=True)
    return dict(scope='floating point diagnostic, units of 1e-6, Gaussian H^-1 only',
        columns=len(cols),raw={n:np.diag(G[n])[-2:].__pow__(.5).tolist() for n in G},
        fits={key:[project(G,list(ns),j) for ns in ((7,),(8,),(7,8),(6,),(6,7,8))]
              for key,j in (('all',-2),('excluding_old',-1))})
if __name__=='__main__':print(json.dumps(run(),indent=1))
