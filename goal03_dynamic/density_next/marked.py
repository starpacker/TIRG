"""A streaming interface for all raw four-uniform kernels and the true earliest mark."""
from modes4 import *
def bank(include=None):
    # A word in H is a tuple of nonzero MOMENTA, not rates. At the cut x its
    # scalar is always Y^4. The early roots are NOT among those momenta.
    partition={}
    for name,plans in tables().items():
        if include is not None and name not in include:continue
        n=len(plans[0])-1
        if n not in partition:partition[n]=partitions(n)
        for g,prior in partition[n].items():
            if sum(map(len,g))+int(name[0])<=4:continue
            for r,words in incidence(name,plans,g).items():
                H=trim(words)
                if not H:continue
                raw=defaultdict(Counter)
                for (p,E,low,U,V),v in prior.items():
                    # Strip the stationary endpoint multiplier.
                    a=U+sum((p-t)*q(k)for k,t in E)
                    b=V+sum(q(k)for k,t in E)
                    move(raw[p,E],shape(low,r),v*h**(n-1),a,b)
                yield (name,g,r),H,{tag:trim(P)for tag,P in raw.items() if any(P.values())}
@cache
def anti(b,j):
    if not b:return [(j+1,F(1,j+1))]
    out=[]
    v=F(D,b)
    for l in range(j,-1,-1):
        out.append((l,v))
        v*=-l*F(D,b)
    return out
def integral(H):
    y=Counter()
    for (a,b,j),v in H.items():
        for l,c in anti(b,j):
            y[a+b]+=c*v
            if l==0:y[a]-=c*v
    return trim(y)
def reverse(A):
    # Return the constant coefficient and normalized marked time kernels
    # for the histories of a single (polynomial H, exposure A) stream row.
    station=Counter()
    checks=Counter()
    hist=defaultdict(Counter)
    for (p,E),P in A.items():
        checks.subtract(integral(P))
        move(station,P,1,-sum((p-t)*q(k)for k,t in E),-sum(q(k)for k,t in E))
        for l in range(p+1):
            early=[(k,t)for k,t in E if t<=l]
            R=sum(q(k)for k,t in early)
            assert R
            t0=-sum((l-t)*q(k)for k,t in early)
            k0=p-l
            mid=any(t>l for k,t in E)
            marked=Counter()
            for i,(b,t)in enumerate(E):
                if t>l:continue
                rem=tuple(sorted((k,max(0,r-l))for j,(k,r)in enumerate(E)if j!=i))
                marked[b,rem]+=1
            for (mark,rem),n in marked.items():
                assert q(mark)+sum(q(k)for k,r in rem if not r)==R
                if mid:
                    assert k0>0
                    y=hist[mark,rem,k0]
                    w=n*h*F(D,R)
                    move(y,P,w,t0)
                    move(y,P,-w,t0-R)
                else:
                    for p0 in ([k0,k0-1]if k0 else [0]):
                        y=hist[mark,rem,p0]
                        for (a,b,j),v in P.items():
                            c=a+t0-R*(k0-p0)
                            for r,t in anti(b-R,j):
                                x=v*t*h*n
                                if p0==k0:
                                    y[c+b-R,R,0]+=x
                                    y[c,b,r]-=x
                                else:
                                    y[c,b,r]+=x
                                    if not r:y[c,R,0]-=x
    C=integral(station)
    checks.update(C)
    for (k,s,i),row in hist.items():
        for t,v in integral(row).items():checks[t]+=v*F(q(k),1000)
    assert not any(checks.values())
    return C,{tag:trim(row)for tag,row in hist.items()if any(row.values())}
def sample():
    # Fixed deterministic algebraic probes, one per distinct arrival pattern.
    seen=set()
    by=Counter()
    for (name,g,r),H,A in bank():
        if (name,g)in seen:continue
        seen.add((name,g))
        C,P=reverse(A)
        by[name]+=1
    return by
if __name__=='__main__':print(json.dumps(sample(),indent=1))
