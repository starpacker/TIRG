"""Compressed creation maps for the marked propagation pilot."""
from fock import *
from itertools import combinations
from array import array
from scipy.sparse import csr_matrix
@cache
def normalize(H):
    return np.sqrt(prod(factorial(x)for x in Counter(H).values())/prod(qv[i]for i in H))
def spectra():
    """Group a normal-ordered matrix by its nonzero annihilation word.
    Exact through one output. Use its creation-space coordinates for >=2 outputs."""
    Y=vertices()
    U=defaultdict(dict)
    Gram=defaultdict(dict)
    W=defaultdict(list)
    for (A,B),c0 in Y.items():
        P=tuple(i for i in A if i!=mc)
        Q=tuple(i for i in B if i!=mc)
        a=len(A)-len(P);c=len(B)-len(Q);d=len(Q)
        if d<=1:
            W[P].append((a,c,d,Q,c0))
            continue
        k=z.total(tuple(ms[x]for x in Q))
        x=z.dot(*(ms[t]for t in Q))if d==2 else 0
        nn=polar(Q)[2]
        w=nn/prod(qv[t]for t in Q)
        Gram[d,k][Q]=(w,x)
        e=c0/np.sqrt(nn*w)
        key=(a,c,d,P,k)
        if x in U[key]:assert abs(U[key][x]-e)<1e-10
        U[key][x]=e
    factor={}
    for loc,G in Gram.items():
        a=sum(w for w,x in G.values())
        b=sum(w*x for w,x in G.values())/a
        c=sum(w*(x-b)**2 for w,x in G.values())
        factor[loc]=np.sqrt(a),b,np.sqrt(c)
    for (a,c,d,P,k),Y in U.items():
        s,b,h0=factor[d,k]
        i=min(Y);j=max(Y)
        v=0. if i==j else (Y[j]-Y[i])/(j-i)
        u=Y[i]-v*i
        assert all(abs(u+v*x-w)<1e-10 for x,w in Y.items())
        assert len(Y)==len(set(x for w,x in Gram[d,k].values()))
        W[P].append((a,c,d,0,s*(u+v*b)))
        if v and h0:W[P].append((a,c,d,1,v*h0))
    return W
@cache
def canon_idx(H,S):
    h,d=repr0(tuple(ms[t]for t in H),S)
    return h,d
def build(X,S,W):
    Y=defaultdict(lambda:[array('i'),array('i'),array('d')])
    blocks=defaultdict(dict)
    for row,word in enumerate(X):
        H=tuple(ms.index(x)for x in word)
        assert tuple(sorted(H))==H
        norm=normalize(H)
        for b in range(min(4,len(H))+1):
            for P in set(combinations(H,b)):
                C=W.get(P)
                if not C:continue
                V=list(H)
                h0=1
                for p in P:
                    h0*=V.count(p)
                    V.remove(p)
                V=tuple(V)
                for a,c,d,Q,e in C:
                    end=len(V)+d
                    if d<=1:
                        v,D=canon_idx(tuple(sorted(V+Q)),S)
                        alpha=(1+V.count(Q[0]))if Q else 1
                        target=v
                    else:
                        v,D=canon_idx(V,S)
                        alpha=F(end,d)
                        target=(v,Q)
                    key=max(d,1),end
                    col=blocks[key].setdefault(target,len(blocks[key]))
                    coeff=norm*np.sqrt(h0*alpha/D)*e
                    axis=0 if not(a or c)else 1
                    I,J,M=Y[axis,d-b]
                    # local row numbers carry the output length, exact or Gram channels
                    base=(max(1,d)+end*4)*1000000+col
                    assert col<1000000
                    for idx,j in enumerate((0,2,4)):
                        if j<a:continue
                        jj=j-a+c
                        I.append(base*8+jj);J.append(row*3+idx)
                        M.append(coeff*np.sqrt(factorial(j)/m**j*F(j,a)*F(jj,c)))
    offsets=np.zeros(40,dtype=int)
    offsets[0]=-1
    size=0
    slices={}
    for key,outputs in sorted(blocks.items()):
        d,n=key
        offsets[d+4*n]=size
        length=len(outputs)
        slices[key]=slice(size,size+length)
        size+=length
    B={}
    for k,(i,j,v) in Y.items():
        r=np.asarray(i)
        row=offsets[r//8000000]*8+r%8000000
        B[k]=csr_matrix((np.asarray(v),(row,np.asarray(j))),shape=(size*8,len(X)*3))
    return B,slices,size
def grams(H,X,S,W,variants):
    B,slices,size=build(X,S,W)
    for key,G in H:
        n=next(iter(G.values())).shape[1]
        A=np.stack([G.get(x,np.zeros((3,n)))for x in X]).reshape(len(X)*3,-1)
        for t,rule in variants.items():
            mats=[M for (axis,k),M in B.items()if rule(axis,k)]
            if not mats:continue
            R=sum(mats)@A
            R=R.reshape(size,8,-1)
            gr=np.zeros((3,9,8,8,A.shape[1]))
            for (d,n),cut in slices.items():
                F=R[cut]
                gr[d-1,n]=np.einsum('ijw,ikw->jkw',F,F,optimize=True)
            yield key,t,gr
@cache
def hermite(n):
    x,w=np.polynomial.hermite_e.hermegauss(n)
    L=np.polynomial.hermite_e.hermevander(x,7)/np.sqrt([factorial(i)for i in range(8)])
    return L,w/np.sqrt(2*np.pi)
@cache
def labels(i,s,k):
    ui=us[root.index(i)]
    opt=[[ (.5,1.)],[(.25,1.)],[(.5-1/t,float(ui[str(t)]))for t in range(6,49,2)]]
    A=[];Y=[];R=[]
    for part,options in enumerate(opt):
        for a,c in options:
            for l in (range(16,93,8)if s else [16]):
                if a<=len(s)/l:continue
                p=1/(a-len(s)/l)
                if p>8:continue
                A.append(p);Y.append(c*shift(i,s,k,a,l));R.append(part)
    return np.asarray(A),np.asarray(Y),np.asarray(R)
def yprice(N,key,gr,ng=24):
    L,w=hermite(ng)
    Y=np.einsum('dnijt,ki,kj->dnkt',gr,L,L,optimize=True)
    U=np.sum(np.sqrt(np.maximum(Y,0.)),axis=0)**2
    A,C,R=labels(*key)
    H=((A[:,None]-1)**np.arange(9))@U.reshape(9,-1)
    H=H.reshape(len(A),ng,N.n)
    V=(np.einsum('rkt,k->rt',H**(A[:,None,None]*.5),w)**(1/A[:,None]))@N.w
    return [float(np.min((C*V)[R==r]))for r in range(3)]
variants={'all':lambda x,d:True,'up':lambda x,d:d>0,'down':lambda x,d:d<0,
         'same':lambda x,d:d==0,'zero':lambda x,d:x==1,'plain':lambda x,d:x==0}
def diagnostic(P,sel=variants,verbose=True):
    v=defaultdict(dict)
    W=spectra()
    print('spectra',len(W),flush=True)
    groups=defaultdict(list)
    for key,G in P.G.items():
        i,s,k=key
        groups[i,tuple(x for x,r in s)].append((key,G))
    for (i,e),H in groups.items():
        X=sorted(set(x for key,G in H for x in G))
        for key,t,B in grams(H,X,stab((i,)+e),W,sel):
            v[t][shape_name(*key)]=yprice(P.N,key,B)
        if verbose:print(abc[i]+''.join(abc[y]for y in e),len(H),len(X),final(v['all'])['total'],flush=True)
    return {t:final(u)for t,u in v.items()}
if __name__=='__main__':
    N=Nodes(10)
    P=Propagate(N).all(inputs(N))
    print(json.dumps(diagnostic(P),indent=1))
