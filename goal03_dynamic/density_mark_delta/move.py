"""Polarize the initial mark against propagated early multipliers. Ten-node pilot."""
from direct import *
from math import gamma,prod
def cases(space):
    with (space/'staticmark_Q3').open('rb')as f:
        for tag,H in groups(space).items():
            for key,G in H:
                x=np.frombuffer(f.read(3*9*8*8*10*8),'<f8').reshape((3,9,8,8,10))
                y=np.frombuffer(f.read(4*4*11*10*8),'<f8').reshape((4,4,11,10))
                assert not np.any(x[1:])
                yield key,x,y
        assert not f.read(1)
def axis(k,r):
    return gamma(1+r*.5)**(1/r)/sqrt(j.q(k))
@cache
def dprice(b):
    # Real drift D_b on a nonzero momentum b; real and imaginary modes paired.
    m=j.ms
    B=np.zeros(9)
    B[1]=j.lin**2/j.q(b)
    for i in m:
        v=tuple(x-y for x,y in zip(b,i))
        if v in e.idx:
            B[2]+=2*(.412+.18*j.z.dot(i,v))**2/(j.q(i)*j.q(v))
        for y in m:
            t=tuple(x-z for x,z in zip(v,y))
            if t in e.idx:B[3]+=1/(6*j.q(i)*j.q(y)*j.q(t))
    return np.sqrt(B)
def lp(U,w,p):
    assert p>=2.
    if p<=2.0000001:return np.sqrt(w@(U**2).sum(axis=0))
    if p>=4:Y=j.exact4(U*((p-1)/3)**(np.arange(9)[:,None,None]*.5))
    else:
        t=2-4/p
        a=(np.sum(U**2*3**(t*np.arange(9)[:,None,None]),axis=0))**.5
        b=j.exact4(U*3**((t-1)*np.arange(9)[:,None,None]*.5))
        Y=a**(1-t)*b**t
    return (w@(Y**p))**(1/p)
@cache
def D(b,p):return float(lp(dprice(b)[:,None,None],np.ones(1),p)[0])
@cache
def rate(k,p):
    # Only previously verified comparison forms.
    M=9*sum(map(abs,k))+j.m*max(map(abs,k))
    return max(0.,min((2*b-(4*(1-1/p)-2*y)*M)/p for b,y in
                   [(40.497,.68261479),(43.27802432937124,.632310375)]))
def bits(mask):return tuple(i for i in range(2)if mask&(1<<i))
def price(key,x,y,T):
    i,s,k=key;u=T.u
    labels=[b for b,t in s]
    f=(1<<len(s))-1
    U,w=j.conditional(x,32)
    @cache
    def lp0(t):return lp(U,w,1/t)
    # Track actual multiplication squared on each output degree. The nonzero
    # Hermite degree is resolved before combining distinct creation choices.
    V={0:lp0(.5)}
    for take in range(1,f+1):
        q=prod(j.q(labels[z])for z in bits(take))
        V[take]=np.linalg.norm(np.sqrt(y[take]).sum(axis=0),axis=0)/sqrt(q)
    consumed=[];whole=f
    t=(k+u)*j.h
    momentum=j.z.total((i,)+tuple(labels))
    L=8.
    for end in sorted({r for b,r in s}|{0},reverse=True):
        elapsed=t-end*j.h
        assert np.min(elapsed)>=-1e-15
        q0=rate(momentum,2)
        @cache
        def field_cost(b,other):
            # Choose a single exponent R for D and a larger one L for scalar slots.
            best=np.full_like(t if hasattr(t,'shape')else u,1e300)
            for R in (6.,8.,10.,12.,14.,16.):
                for extra in ([20.,32.,48.]if other or consumed else [24.]):
                    exponent=.5-1/R-len(other)/extra
                    base=lp0(exponent-len(consumed)/extra)
                    p=exponent
                    cost=D(b,R)*prod(axis(v,extra)for v in other+tuple(z[0]for z in consumed))
                    mom=momentum
                    z=t
                    for v,h in reversed(consumed):
                        cost=cost*np.exp((h-z)*rate(mom,1/p))
                        p-=1/extra;mom=j.z.total((mom,v));z=h
                    cost=cost*np.exp(((k+u)*j.h-z)*rate(mom,1/p))
                    # Propagate from t back to the current interval. Discount
                    # e^{-q0 l} in the weighted scalar inequality conservatively.
                    cost=cost*np.exp(elapsed*max(0.,rate(momentum,1/exponent)-q0))
                    best=np.minimum(best,cost*base)
            return best
        R={0:V[0]}
        for sub in sorted((m for m in V if m),key=lambda x:len(bits(x))):
            source=0.;noise=0.
            counts=Counter(labels[z]for z in bits(sub))
            for b,n in counts.items():
                z=next(z for z in bits(sub)if labels[z]==b)
                hide=sub^(1<<z)
                noise+=n*n*R[hide]**2
                source+=n*field_cost(b,tuple(labels[h]for h in bits(hide)))
            R[sub]=np.sqrt(V[sub]**2+elapsed*noise)+elapsed*source
        switched=sum(1<<a for a,(b,r) in enumerate(s)if r==end)
        whole^=switched
        V={m:np.exp(elapsed*q0)*R[switched|m]for m in R if (whole&m)==m}
        consumed.extend((labels[v],end*j.h)for v in bits(switched))
        t=end*j.h
        momentum=j.z.total((i,)+tuple(labels[v]for v in bits(whole)))
    assert list(V)==[0]
    return float(T.w@V[0])
def pilot(space):
    tab=json.loads((here0/'order3.json').read_bytes())
    old=tab['prices'];summary={}
    T=e.Nodes(10)
    raw={}
    for key,x,y in cases(space):
        tag=j.shape_name(*key)
        y0=old[tag][0]
        val=price(key,x,y,T)
        summary[tag]=[min(y0,val)]+old[tag][1:]
        raw[tag]=val
    z=account(np.array(j.account(summary)['units']))
    print(z)
    save('move',dict(transport=raw,result=z))
if __name__=='__main__':pilot(Path(sys.argv[1]))
