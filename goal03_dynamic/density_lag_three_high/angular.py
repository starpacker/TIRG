"""Refine the Fock cost by the momentum actually transferred, averaged before D3 symmetrization."""
from ellipse import *
from itertools import combinations
from math import prod
def scalar(x):
    return x@np.array([1024,32,1],np.int32)
order=np.unique(orbit_codes)
slot=np.searchsorted(order,orbit_codes)
rot=sym.argmin(axis=0)
basis=[idx[tuple(a)]for a in np.eye(3,dtype=np.int32)]
A=f.ix[sym[:,basis]]
assert np.all(np.einsum('ra,rab->rb',f.ix,A[rot])==f.ix[orbit_codes])
mom=scalar(f.ix)
@cache
def table():
    T=defaultdict(lambda:np.zeros(32769))
    B=np.zeros((4,len(order),123,28))
    for (P,Q),x in f.vertices().items():
        a,b=len(P),len(Q)
        c=lambda H:prod(factorial(n)for n in Counter(H).values())
        p=sum(mom[k]for k in P)
        T[a,b][p+16384]+=x*x*c(P)*c(Q)/(factorial(a)*factorial(b))
        if a==1 and b>1 and P[0]==orbit_codes[P[0]]:
            j=slot[P[0]]
            mass=sum(K[k]for k in Q)
            for k in Q:B[b,j,k,mass]+=x*x*c(Q)/b
    for g in T.values():np.testing.assert_allclose(g,g[::-1],rtol=1e-11)
    for r in (2,3):
        for j in order:np.testing.assert_allclose(B[r,slot[j]].sum(axis=0),spectral()[r,j]*(q[j]/1000.),rtol=5e-11)
    return T,B
def convolution():
    vec=np.arange(-6,7)
    p=scalar(np.stack(np.meshgrid(vec,vec,vec,indexing='ij'),axis=3).reshape(-1,3))
    mapping=np.full(32769,-1,int);mapping[p+16384]=np.arange(len(p))
    return p,mapping
def marginals(V,R,n,r,a,theta,M,lookup,unscaled):
    agg=np.zeros((len(V),28))
    fixed=np.zeros(len(V))
    for t in range(0,min(a,r)+1):
        if a-t>n-1:continue
        for combs in combinations(range(n-1),a-t):
            pred=mom[R[:,combs]].sum(axis=1)
            if t==0 or t==r:
                if t:pred+=mom[V]
                fixed+=theta[16384+pred]
                continue
            # t=1 and t=r-1 exhaust all mixed resplits for r=2,3.
            vec=f.ix[R[:,combs]].sum(axis=1)
            if t==2:vec=-vec-f.ix[V]
            tags=lookup[16384+scalar(np.einsum('ra,rab->rb',vec,A[rot[V]]))]
            assert tags.min()>=0
            agg+=comb(r,t)*M[slot[V],tags]
    agg+=fixed[:,None]*unscaled[V]
    return agg
def gram_blocks(E,N):
    T,B=table()
    from math import comb
    p,lookup=convolution()
    ids,Y,_,_=arrays(E,N)
    H=digest(ids,5);degree,_,metric=metrics(ids,z0(E))
    gv={}
    for n,r in ((4,3),(5,2),(5,3)):
        L=n+r-1
        states=H[degree==n,-n:]
        U=Y[degree==n]
        upper=np.triu_indices(18)
        mass=K[states].sum(axis=1)
        w=metric[degree==n]*comb(L,r)
        G={}
        for j in range(n):
            V=states[:,j]
            R=np.delete(states,j,axis=1)
            shift=mass-K[V]
            G[j]=V,R,shift,np.argsort(shift)
        unscaled=spectral()[r,orbit_codes]*(q/1000.)[:,None]
        for (a,b),theta in sorted(T.items()):
            m=L-a+b
            if m<4:continue
            # transfer_theta = θ(p+u), u one uniformly chosen output leg
            h=theta[16384+p[:,None]+mom]
            M=h@B[r]
            assert M.shape==(len(order),len(p),28)
            W=np.zeros((64,len(upper[0])))
            for V,R,shift,inds in G.values():
                # Only the 28 discrete kinetic sums have to be retained.
                agg=marginals(V,R,n,r,a,theta,M,lookup,unscaled)
                base=np.bincount(shift)
                off=0
                for a0,num in enumerate(base):
                    if not num:continue
                    use=inds[off:off+num];off+=num
                    y=U[use];J=(y[:,:,None]*y[:,None,:])[:,upper[0],upper[1]]
                    W[a0:a0+28]+=agg[use].T@(J*w[use,None])
            W*=factorial(a)*factorial(m)/factorial(m-b)
            Y0=np.empty((64,18,18))
            Y0[:,upper[0],upper[1]]=W
            Y0[:,upper[1],upper[0]]=W
            gv[n,r,a,b]=Y0
        print(code(E),'energy blocks',n,r,len(gv),flush=True)
    return gv
def production(E,N):
    G=gram_blocks(E,N)
    X=transfers(E,N)
    rows=defaultdict(list)
    for (n,r,a,b),M in G.items():
        L=n+r-1;m=L-a+b
        rates=9000*np.arange(64)+2974*L
        T=op_series(N,rates)
        J=np.einsum('rti,rij,ruj->tu',T,M,T,optimize=True)
        rows[m].append(J)
        # global domination by the old block, independent of any particular time shape
        bound=table()[0][a,b].max()*factorial(L)*factorial(m)/factorial(L-a)**2
        assert np.linalg.eigvalsh(X[n,r]*bound-J).min()>-1e-11*np.linalg.norm(X[n,r]*bound)
    ids,_,V,_=arrays(E,N)
    for (n,r),J in direct_terms(E,ids,V).items():rows[n+r-1].append(J)
    return dict(rows)
def assess_angular(E,N):
    G=production(E,N)
    shapes=N.assignment(E)
    v=f.Nodes(10)
    values={};summary={}
    Z=np.zeros(10)
    for tag,T in shapes.items():
        bound=np.zeros((10,len(T)))
        for m,p in G.items():
            A=np.einsum('ti,nij,tj->nt',T,p,T,optimize=True)
            bound[m]=np.sqrt(np.maximum(A,0)).sum(axis=0)
        val=direct(*key(tag.replace('-','/')),bound**2)
        values[tag]=val.tolist()
        summary[tag]=(bound@v.w).tolist()
        Z+=bound@v.w
    result=aggregate(values,lambda _:True)
    print(code(E),Z,result['total'],flush=True)
    return dict(shapes=summary,scale=Z.tolist(),price=result,gram={k:np.asarray(v).tolist()for k,v in G.items()})
def run():
    N=Time(18);m={}
    for E in selected():m[code(E)]=assess_angular(E,N)
    s=sum(np.array(a['price']['matrix'])for a in m.values())
    s[:,3]*=.5
    m['joint']=fees(s)
    print('joint',m['joint'])
    return m
if __name__=='__main__':
    m=run()
    path=stage/'angular.json'
    if '--store'in sys.argv:
        with path.open('x')as g:json.dump(m,g,separators=(',',':'));g.write('\n')
    else:
        old=json.loads(path.read_bytes())
        np.testing.assert_allclose(m['joint']['matrix'],old['joint']['matrix'],rtol=2e-7,atol=1e-10)
