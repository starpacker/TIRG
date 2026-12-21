"""Keep the true early propagator. Duhamel from the readout to the last force."""
from signed import *
from tighter import circular
from numpy.polynomial.legendre import legvander
N=f.Nodes(10)
@cache
def shifts(tag,at):
    i,s,k=key(tag)
    field=f.read('density_multiplier_t/inputs.json')['moments'][str(tuple(sorted(map(abs,i))))]
    rows=[]
    for a,y in [(.5,1),(.25,1)]+[(.5-1/t,float(field[str(t)])) for t in range(4,25,2)]:
        block=[]
        for l in range(12,117,4):
            if a-1/l<.125:continue
            block.append((a-1/l,y*f.shift(i,s,k-int(at),a,l)))
        rows.append(block)
    return rows
def price(tag,U,at=False):
    # Vectorized original circular bound at p>=2, using optimal l.
    A=shifts(tag,at)
    P=np.array([1/x for row in A for x,y in row])
    Y=np.array([y for row in A for x,y in row])
    na=np.r_[0,np.cumsum(list(map(len,A)))]
    n=np.arange(len(U))
    B=U*U
    a=np.minimum(1.,2-4/P)
    z=np.where(P>=4,(P-1)/3,3**(a-1))
    L=(z[:,None]**(.5*n))[:,:,None]*U[None,:,:]
    from tighter import gram4
    g=gram4(len(U))
    C=np.zeros((len(P),2*len(U)-1,U.shape[1]))
    for j,k,d in zip(*np.nonzero(g)):
        if j>=k:C[:,d]+=((1+(j!=k).item())*g[j,k,d])*L[:,j]*L[:,k]
    R=np.minimum(np.sqrt((P[:,None]-1)**n@B),(8/3*(C*C).sum(1))**(.25*a[:,None])*((3**(a[:,None]*n))@B)**(.5*(1-a[:,None])))
    costs=Y*(R[:,0] if at else R@N.w)
    l=np.minimum.reduceat(costs,na[:-1])
    return np.array([*l[:2],min(l[2:])])
def operators():
    op=np.zeros((13,11))
    val=Counter()
    for (a,b,p),d in lc.kernels().items():val[a,b]=max(val[a,b],sqrt(sum(d.values())))
    for (a,b),x in val.items():
        for m in range(a,11):
            n=m-a+b
            if n:op[n,m]+=sqrt(factorial(m)*factorial(n))/factorial(m-a)*x
    np.testing.assert_allclose(op[:-1,5:10],np.array(read('rough')['matrix'])[:,5:],rtol=3.e-12)
    return op
@cache
def tail(cells,rates):
    r=np.asarray(rates)[:,None]*f.h
    T=np.arange(cells)[:,None]+N.u
    W=np.zeros((1+cells*10,len(rates),cells*10))
    for j,t in enumerate(np.r_[0.,T.ravel()]):
        a=int(t)
        for k in range(a,cells):
            u=max(t-k,0.)
            x=u+(1.-u)*N.u
            M=legvander(2*x-1,9)@N.inv
            W[j,:,10*k:10*k+10]=((1.-u)*N.w*np.exp(-r*(x+k-t)))@M
    return W
def channels(X,U,g):
    out=defaultdict(list)
    for k in X.files:
        if k=='labels' or k[0]not in g:continue
        m=int(k[1:])
        for M in U@X[k]@U.T:
            v,Q=np.linalg.eigh(.5*(M+M.T))
            R=Q*np.sqrt(np.maximum(v,0.))
            if R.any():out[m].append(R)
    return out
def minor(X,A,U,g):
    tot=sum(abs(x) for x in np.sum(A,axis=0))
    W=np.zeros((11,1+len(U)))
    for m,rows in channels(X,U,g).items():
        rates=tuple(2.974*m+9*np.arange(tot,9*m+1,2))
        T=tail(len(U)//10,rates)
        Z=np.concatenate([T[:,0:1]+T[:,-1:],np.diff(T,axis=1)],axis=1)/2
        for R in rows:
            W[m]+=np.linalg.norm(Z@R,axis=-1).sum(axis=1)
    return W
def run2(work):
    op=operators()
    rows={}
    for A in groups():
        if len(A)!=2:continue
        with collect(A,work)as X:
            for tag,b,cells,V in selectors(X):
                for j in sorted(set(i for i,k in cells)):
                    ks=[k for i,k in cells if i==j]
                    U=np.vstack([W for (i,k),W in zip(cells,np.split(V,len(cells)))if i==j])
                    assert ks==list(range(j,j+len(ks)))
                    data={}
                    for g in ['lh','l','h']:
                        raw=total(X,U,g)
                        W=minor(X,A,U,g)
                        d5=f.h*op@W[:,1:]
                        early=price(tag+str(j)+'/'+str(j),W[:,0:1],True)
                        init=np.zeros(3);rem=init.copy()
                        for t,k in enumerate(ks):
                            key0=tag+str(j)+'/'+str(k)
                            sl=slice(t*10,t*10+10)
                            a0=price(key0,raw[:,sl])
                            if g=='lh' and t==0:
                                np.testing.assert_allclose(a0,direct(*key(key0),raw[:,sl]**2)[:3],rtol=1e-12)
                            init+=a0
                            rem+=price(key0,d5[:,sl])
                        data[g]=dict(initial=init.tolist(),at=early.tolist(),cost=rem.tolist())
                    rows[tag+str(j)]=data
                    print(tag,j,np.round(list(data['lh'].values()),4).tolist(),flush=True,file=sys.stderr)
    return {k:aggregate({t:v['lh'][k]for t,v in rows.items()},lambda _:True)for k in ['initial','at','cost']}|dict(rows=rows)
if __name__=='__main__':print(json.dumps(run2(Path(sys.argv[1])),indent=1))
