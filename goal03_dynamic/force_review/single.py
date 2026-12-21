"""Eliminate shell concentration costs by a second fixed-output Gaussian estimate."""
from weighted_force import *
import weighted_force as W
orig=graph.sig


@cache
def sig(K,kind,f,theta):
    if kind!='single':return orig(K,kind,f,theta)
    a,b0,op=f
    assert op
    H=next(i for i,t in S.items() if t==K)
    # One output with no shell average. The shared total momentum is kept
    # as a literal signed label on the whole Fourier lattice.
    tables=upstream.bins(K,'D')[0]
    entries=[u for u in tables if u[:2]==(a,b0)]
    gram=defaultdict(Counter)
    for t in entries:
        for (free,h,k),val in tables[t].items():
            key=subtract(h,(H,)) if b0 else h
            gram[t,t[3]-free][key]+=val*(up(F(1,k),theta/b0) if b0 else 1)
    result=Counter()
    for x,y in product(entries,repeat=2):
        for h in range(min(x[3],y[3])+1):
            raw=sum(t*gram[y,h][key] for key,t in gram[x,h].items())
            n=comb(x[3],h)*comb(y[3],h)*prod(range(1,h+1))
            result[x[2]+y[2],x[3]+y[3]-2*h]+=graph.ceilup(n*rt(raw))
    return result


# Function override is limited to this Python process. It adds a distinct cache key.
graph.sig=sig
@cache
def better(K,kind,f,xi,v,i,t,p):
    orig_value=one(K,kind,f,xi,v,i,t,p)
    a,b0,op=f
    if not op:return orig_value
    A=p*a+i
    B=p*b0+t
    best=orig_value
    for R in ranks:
        if R<A+B:continue
        x=F(A+B,R)
        theta=2*x/p if b0 else F()
        z=gauss(K,'single',f,theta,xi,v,1-x,p)
        if z is not None:best=min(best,displacement(A,B,R,p*theta)*z)
        if not A+B:break
    return best


if __name__=='__main__':
    W.one=better
    print(json.dumps(W.report(),indent=2))
