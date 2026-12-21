"""Input first and second occupation moments for the true terminal orientation."""
from end3 import *
from dual import sets_j
from collections import defaultdict
from itertools import combinations,combinations_with_replacement
def orbit(E):
    return sym[list(f.stab((active(E),)))]
def needed(E):
    pairs={()}
    for i,j in combinations(E,2):
        for g,h in product([idx[i],122-idx[i]],[idx[j],122-idx[j]]):
            pairs.update([(g,),(h,),tuple(sorted((g,h)))])
    return sorted(pairs,key=lambda x:(len(x),x))
def count(H,k):return (H==k).sum(axis=1)
def metric_occ(E,H):
    S=needed(E)
    O=orbit(E)
    nbs={j:count(H,j).astype(float)for j in np.unique(O[:,[v for a in S for v in a]])}
    def item(q):
        if not q:return np.ones(len(H))
        a=nbs[q[0]]
        if len(q)==1:return a
        return a*(nbs[q[1]]-(q[0]==q[1]))
    return {h:sum(item(tuple(r[list(h)]))for r in O)/len(O)for h in S},nbs
def projection(E,I,W,n,r):
    # U2 source columns already scaled by their gamma norm.
    S=needed(E);G=orbit(E);L=n+r-1
    nb=64
    out={h:np.zeros((nb,18,18))for h in S}
    mod=np.argmin(G,axis=0)
    rep=np.min(G,axis=0)
    tmpcode=0
    for j0 in np.unique(rep):
        source=[];index=[]
        for t in range(n):
            hit=np.nonzero(rep[I[:,t]]==j0)[0]
            if len(hit)==0:continue
            S0=np.delete(I[hit],t,axis=1)
            V=G[mod[I[hit,t]]]
            source.append(np.take_along_axis(V,S0,axis=1))
            index.append(hit)
        if not source:continue
        R=np.vstack(source);rows=np.concatenate(index)
        m=K[R].sum(axis=1)
        order=np.argsort(m)
        Q,l,c=sets_j(int(j0),r)
        c=c*comb(L,r)*factorial(r)*(-1/6 if r==3 else -.412-.18*(f.ix[Q[:,0]]*f.ix[Q[:,1]]).sum(axis=1))/iv[j0]
        QM,nQ=metric_occ(E,Q)
        RM,nR=metric_occ(E,R)
        meanQ={p:np.bincount(l,weights=c*v,minlength=28)for p,v in QM.items()}
        allQ={p:np.bincount(l,weights=c*v,minlength=28)for p,v in nQ.items()}
        table=defaultdict(list)
        for h in S:
            if len(h)!=2:continue
            j,k=h
            for a,b in ((j,k),(k,j)):
                q0=defaultdict(list)
                for t in G:q0[int(t[a])].append(allQ[t[b]])
                for g0,h0 in q0.items():table[h].append((g0,sum(h0)/len(G)))
        p=0
        for a0,num in enumerate(np.bincount(m)):
            if not num: continue
            use=order[p:p+num];p+=num
            X=W[rows[use]]
            base=X.T@X
            one={g:X.T@(X*h[use,None])for g,h in nR.items()if h[use].any()}
            block=slice(a0,a0+28)
            for h in S:
                out[h][block]+=meanQ[h][:,None,None]*base
                if not h:continue
                u=RM[h][use]
                if u.any():out[h][block]+=meanQ[()][:,None,None]*(X.T@(X*u[:,None]))
                for z0,a in table[h]:
                    if z0 in one:out[h][block]+=a[:,None,None]*one[z0]
    T=op_series(Time(18),9000*np.arange(nb)+2974*L)
    return {h:np.einsum('rti,rij,ruj->tu',T,M,T,optimize=True)for h,M in out.items()}
def pack(k):return str(tuple(int(j)for j in k))
def build(E):
    inp=np.load(tmp/(code(E)+'18.npz'))
    ids=inp['h2'];d,_,w=metrics(ids,z0(E))
    X=inp['v2']*np.sqrt(w)[:,None]
    V=inp['v3']*np.sqrt(w)[:,None]
    I=digest(ids,5)
    out=defaultdict(list)
    for n,r in ((4,3),(5,2),(5,3)):
        R=I[d==n,-n:]
        a=projection(E,R,X[d==n],n,r)
        out[str(n+r-1)].append({pack(h):M.tolist()for h,M in a.items()})
        print(code(E),n,r,flush=True)
    del X
    for n in (4,5):
        H=I[d==n,-n:];B=V[d==n]
        occ,_=metric_occ(E,H)
        out[str(n)].append({pack(h):(B.T@(B*t[:,None])).tolist()for h,t in occ.items()})
    return dict(out)
def run():
    return {code(E):build(E)for E in selected()}
if __name__=='__main__':
    Q=run()
    p=site/'counted.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(Q,g,separators=(',',':'));g.write('\n')
    else:
        old=read(p)
        for s,x in Q.items():
            for m,blocks in x.items():
                for a0,b in zip(blocks,old[s][m]):
                    for z0,t in a0.items():np.testing.assert_allclose(t,b[z0],rtol=3.e-8,atol=1.e-24)
