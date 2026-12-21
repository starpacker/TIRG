"""Exact momentum and multiplicity selection on each pre-D3 orbit, HS screening."""
from record import *
from math import comb
@cache
def kernels():
    table=defaultdict(Counter)
    def perm(x):
        return factorial(len(x))//prod(factorial(h)for h in Counter(x).values())
    codep=f.ix@np.array([1,13,169])
    for (P,R),v in f.vertices().items():
        p=sum(int(codep[k])for k in P)
        table[len(P),len(R),p][R]+=v*v/(perm(P)*perm(R))
    return table
def dynamic():
    # D4 projection. Incoming m and outgoing n. Coarse only.
    V=Counter()
    for (a,b,p),d in kernels().items():V[a,b]=max(V[a,b],sqrt(sum(d.values())))
    Z=np.zeros((12,10))
    for (a,b),x in V.items():
        for m in range(5,10):
            n=m-a+b
            Z[n,m]+=sqrt(factorial(m)*factorial(n))/factorial(m-a)*x
    return Z
def load0(tag):
    F=np.load(tag)
    return tuple(F[k]for k in ('i','V','tags','L','S','K','G'))
@cache
def grouped(V,a,b,p):
    # Creation words with identical observed occupations are interchangeable.
    tab=Counter()
    for R,v in kernels().get((a,b,p),{}).items():
        h=tuple(y for i in V for y in (R.count(i),R.count(122-i)))
        tab[sum(int(K[j])for j in R),h]+=v
    return tab
@cache
def entry(V,mk,a,b,p,r):
    w=Counter()
    for (k,hits),v in grouped(tuple(V),a,b,p).items():
        scale=v
        for i,h in enumerate(V):
            if mk>>i&1:
                m=(r>>(6*i))%8+hits[2*i]+1
                k+=int(K[h])
            else:
                m=(r>>(6*i+3))%8+hits[2*i+1]
                k-=int(K[h])
            scale*=iv[h]*m
        if scale:w[k]+=scale
    return w
def channels(path,lower=6,custom=None):
    i,V,tags,L,S,X,G=load0(path)
    if custom is not None:L=custom
    V=tuple(map(int,V))
    size=len(V)
    n,a,k,p,r=decode(X)
    ans={}
    for mk in range(1<<size):
        added=2*mk.bit_count()-size
        for A,B in [(1,0),(1,1),(1,2),(1,3),(2,1),(2,2)]:
            by={}
            for h in range(1,8-size):
                o=h-A+B
                m=o+added
                if m<lower:continue
                rows=[];cols=[];weights=[]
                scale=factorial(h)*factorial(o)/(factorial(h-A)**2*comb(h,A))
                for t in np.flatnonzero((n==h)&(a==A)):
                    label=int(p[t]),int(r[t])
                    if label not in by:by[label]=entry(V,mk,A,B,*label)
                    for j,x in by[label].items():
                        K0=int(k[t])+j
                        assert 1<=K0<=9*m
                        rows.append(K0);cols.append(t);weights.append(x*scale)
                if not rows:continue
                W=coo_matrix((weights,(rows,cols)),shape=(9*m+1,len(G))).tocsr()
                # The old rank and the new total kinetic energy are now fixed.
                U=(W@G.reshape(len(G),-1)).reshape(9*m+1,*G.shape[1:])
                T=L[mk,tags[:,0]==m]
                energy=np.einsum('ktr,krs,kts->kt',T,U[1:],T,optimize=True)
                assert energy.min()>-1e-12
                ans[m,h,A,B,mk]=np.sqrt(np.maximum(0,energy))
    return ans
def combine(out):
    by=defaultdict(list)
    for (m,*_),v in out.items():by[m].append(v)
    v=np.zeros((10,30))
    for m,items in by.items():v[m]=np.linalg.norm(sum(items),axis=0)
    return v
def norm(v):
    return (v.reshape(v.shape[0],3,10)@f.Nodes(10).w).sum(axis=1)
def price(label,C):
    i=f.root['acd'.index(label)]
    R=sum(direct(i,(),k,C[:,10*k:10*(k+1)]**2)for k in range(3))
    R[3]/=3
    return R
def bill(D):
    parts=[]
    for k in 'acd':
        parts.append(price(k,D.get(k,np.zeros((12,30)))))
    return fees(np.asarray(parts))
def run(work):
    rate=dynamic()
    print('D4',rate[:,6:],flush=True)
    parts={};cases={}
    for label in ('a','ac','dac','d','dc','ddc'):
        grouped=channels(work/(label+'.npz'))
        symbol='a'if label in('a','ac','dac')else'd'
        x=combine(grouped)
        branch={str(key):float(norm(np.linalg.norm(t,axis=0)[None,:])[0])for key,t in grouped.items()}
        current=rate@x
        print(label,norm(x)[6:],norm(current),price(symbol,current),flush=True)
        cases[label]=dict(orders=norm(x).tolist(),terms=branch)
        parts[label]=x
    x={s:sum(parts[k]for k in group)for s,group in [('a',('a','ac','dac')),('d',('d','dc','ddc'))]}
    d={s:rate@y for s,y in x.items()}
    r=bill(d)
    print(r,flush=True)
    return dict(cases=cases,total=r,op=rate.tolist(),source={k:t.tolist()for k,t in x.items()})
if __name__=='__main__':
    data=run(Path(sys.argv[1]))
    if '--store'in sys.argv:
        with (folder/'scale.json').open('x',encoding='ascii')as fo:json.dump(data,fo,indent=1);fo.write('\n')
