"""Bound high creation on a *signed temporal combination*, before any D4 restriction."""
from shift import *
from math import comb
from budget import gram as metric
orbit_codes=np.min(sym,axis=0)
@cache
def spectral():
    # Rate-resolved rank-two and rank-three Wick energies of an ordered drift component.
    v=np.zeros((4,123,28))
    support=np.unique(orbit_codes)
    F=force()
    for s in support:
        j=s
        k=f.ms[j]
        for i,h in enumerate(f.ms):
            g=tuple(x-y for x,y in zip(k,h))
            if g in idx:
                p=idx[g]
                v[2,s,int(K[i])+K[p]]+=2*(-.412-.18*z.dot(h,g))**2*iv[i]*iv[p]
            for t,l in enumerate(f.ms):
                u=tuple(x-y for x,y in zip(g,l))
                if u in idx:
                    p=idx[u];v[3,s,int(K[i])+K[t]+K[p]]+=iv[i]*iv[p]*iv[t]/6
        for d in (2,3):np.testing.assert_allclose(v[d,s].sum(),F[d,orbit_codes==j],rtol=2e-11)
    return v
def prep(E,timer):
    ids,U2,U3,d=arrays(E,timer)
    high=spectral();k=z0(E)
    n,lam,w=metrics(ids,k)
    W=digest(ids,5)
    G={}
    for rank in (4,5):
        src=U2[n==rank]
        H=W[n==rank,-rank:]
        mass=K[H].sum(axis=1).astype(int)
        for order in ([3]if rank==4 else [2,3]):
            G[rank,order]=np.zeros((64,len(timer.x),len(timer.x)))
        for s in np.unique(orbit_codes):
            counts=(orbit_codes[H]==s).sum(axis=1)
            wt=w[n==rank]*(2.974+9*K[s])*counts
            for a in set(mass[counts>0].tolist()):
                use=(mass==a)&(counts>0)
                g=metric(src[use],wt[use])
                for order in ([3]if rank==4 else [2,3]):
                    n0=rank+order-1
                    for r,h in enumerate(high[order,s]):
                        if h:
                            G[rank,order][a-K[s]+r]+=g*comb(n0,order)*h
    return G
def transfers(E,timer):
    G=prep(E,timer)
    Z={}
    for (k,s),powers in G.items():
        n=k+s-1
        rates=np.arange(64)*9+n*2.974
        R=timer.quad
        W=[]
        for v in timer.x:
            y=v*R.u
            m=timer.interp(y)
            W.append((np.exp(-f.h*rates[:,None]*(v-y))*R.w*f.h*v)@m)
        W=np.stack(W,axis=1)
        Z[k,s]=np.einsum('rti,rij,ruj->tu',W,powers,W,optimize=True)
    return Z
def assess(E,timer):
    Z=transfers(E,timer)
    ids,U2,U3,d=arrays(E,timer)
    prior=direct_terms(E,ids,U3)
    op=np.asarray(json.loads((local/'middle5.json').read_bytes())['op'])
    N=f.Nodes(10)
    values={};series={};naive={}
    for tag,T in timer.assignment(E).items():
        powers=subject(T,Z)
        tail=op@powers
        # These low responses are already explicit in the coupled <=5 estimate.
        tail[:4]=0
        tail[:8]+=subject(T,prior)
        rate=direct(*key(tag.replace('-','/')),tail**2)
        values[tag]=rate.tolist()
        series[tag]=dict(high_in=(powers[-2:]@N.w).tolist(),out=(tail@N.w).tolist())
    return dict(scale=series,price=aggregate(values,lambda _:True))
def run():
    m={};T=Time(18)
    for E in selected():
        a=assess(E,T);m[code(E)]=a
        print(code(E),np.sum([v['high_in']for v in a['scale'].values()],axis=0),a['price']['total'],flush=True)
    s=sum(np.array(a['price']['matrix'])for a in m.values())
    s[:,3]*=.5
    m['joint']=fees(s)
    print('joint',m['joint'])
    return m
if __name__=='__main__':
    m=run()
    path=stage/'norms.json'
    if '--store'in sys.argv:
        with path.open('x')as g:json.dump(m,g,indent=1);g.write('\n')
    else:
        old=json.loads(path.read_bytes())
        np.testing.assert_allclose(m['joint']['matrix'],old['joint']['matrix'],rtol=2e-7,atol=1e-10)
