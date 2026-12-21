"""One same-time spectator beside the forward defect: absolute third moments."""
from measure import (F,cache,graph,up,upstream,orient,displacement,ranks,fs,
                     Uterms,K,keys,singleG,seq,high,single,prod,out,sys,json,comb)
assert __debug__
p=3


def baseline(pair,n):
    j,k=pair
    D=F(high[str(K[j])]['4'][n])
    X=F(single[str(K[k])]['12'][n])
    return up(D**3*X,F(1,4))


@cache
def coupled(K0,kind,mode,theta,g,l,inv):
    # E[ xi^(g/inv) V^(l/inv) Z^(3/(2 inv)) ]^inv.
    if not inv:
        z=graph.intensity(K0,kind,mode,theta,g,l,inv)
        return None if z is None else up(z,F(p,2))
    step=2 if mode[1] and mode[2] else 1
    ans=F(1)
    for z0,u in fs.adjacent(F(p,2)/(inv*step)):
        mid=F(1)
        for g0,v in fs.adjacent(g/inv):
            d=F(1)
            for v0,w in fs.adjacent(l/(2*inv)):
                x=graph.gmoment(K0,kind,mode,theta,z0*step,g0,v0)
                d*=up(x,w)
            mid*=up(d,v)
        ans*=up(mid,u)
    return up(ans,inv)


@cache
def gaussian(K0,mode,theta,g,l,inv,spectator,gpow):
    a,b,random=mode
    kind='single' if random else 'D'
    if not gpow:
        v=coupled(K0,kind,mode,theta,g,l,inv)
        if v is None:return None
        # A single deterministic input is the exact D_j direction W_j.
        return v*(up(upstream.sized[K0],F(p,2)) if b==1 and not random else 1)
    if not inv:return None
    vals=[]
    if not random:
        z=coupled(K0,kind,mode,theta,g,0,inv)
        if b==1:z*=up(upstream.sized[K0],F(p,2))
        for u in ((F(1),) if not l else (F(1,2),F(2,3))):
            t=inv*u
            v=F(1)
            if l:
                v=prod(up(graph.gmoment(K0,kind,mode,theta,0,0,i),w*(inv-t))
                       for i,w in fs.adjacent(F(l,2*(inv-t))))
            vals.append(z*v*singleG(spectator,gpow,t))
    else:
        for h in [F(1,2),F(2,3),F(1,3)]:
            t=inv*h
            if t<F(1,12):continue
            z=coupled(K0,kind,mode,theta,g*h,l,t)
            extra=prod(up(F(graph.abs_g(j),graph.unit),w*(inv-t))
                       for j,w in fs.adjacent(F(g,inv)))
            vals.append(z*extra*singleG(spectator,gpow,inv-t))
    return min(vals) if vals else None


@cache
def sector(pair,mode,g,l,i,v,wp):
    j,k=pair
    a,b,random=mode
    mults={h:(wp if h==k else 0) for h in K}
    if b==1 and not random:
        mults[j]+=p
        b=0
    m=sum(mults.values())
    A=i+p*a
    B=v+p*b+m
    values=[]
    for r in ranks:
        if r<A+B:continue
        x=F(A+B,r)
        e=min(F(m),2*x)
        for t in ({e,F()} if e and b else [e]):
            theta=(2*x-t)/p if b else F()
            k0=displacement(A,B,r,p*theta+t)*orient(tuple(mults.values()),x,t)
            y=gaussian(K[j],mode,theta,g,l,1-x,k,p-wp)
            if y is not None:values.append(k0*y)
        if A+B==0:break
    assert values,(pair,mode,g,l,i,v,wp)
    return min(values)


def calculate(pair,n):
    val=F()
    for g,l,i,v,c in Uterms(n):
        for wp in range(4):
            z=sum(up(sector(pair,f,g,l,i,v,wp),F(1,3)) for f in keys(pair[0]))
            val+=comb(3,wp)*c*z**3
    ref=baseline(pair,n)
    return dict(direct=out(val),baseline=out(ref),upper=out(min(val,ref)))


def report():
    data={}
    for pair in seq:
        data[pair]=[calculate(pair,n) for n in (0,1)]
        print(pair,[(x['direct'],x['baseline']) for x in data[pair]],file=sys.stderr,flush=True)
    return data


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
