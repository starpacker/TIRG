"""Joint Wick graph in each fixed displacement sector. All kernel bins are nonnegative."""
from check import *
from math import prod
unit=10**18
def ceilup(x):return ceil(unit*x)
def addp(A,B):
    G=Counter()
    for (a,i),x in A.items():
        for (b,j),y in B.items():
            v=x*y
            for s in range(min(i,j)+1):
                G[a+b,i+j-2*s]+=v*comb(i,s)*comb(j,s)*factorial(s)
    return G
@lru_cache(None)
def baseV(n):
    if n==0:return {(0,0):1}
    V={(0,0):ceilup(sum(1/(mass+j) for j in kp.values())),
       (0,2):ceilup(rt(sum(1/(mass+j)**2 for j in kp.values())))}
    return addp(baseV(n-1),V)
@lru_cache(None)
def orb(u):
    return tuple(sorted(map(abs,u)))
@lru_cache(None)
def size(o):
    return 2**sum(bool(i) for i in o)*6//prod(factorial(n) for n in Counter(o).values())
@lru_cache(None)
def sig(K,kind,key,theta):
    a,b,op=key
    G=Counter()
    f,d=bins(K,kind)
    if not op:
        A={i[2]:rt(cost_power(K,kind,i,theta)) for i in d if i[:2]==(a,b)}
        for e,x in A.items():
            for g,y in A.items():G[g+e,0]+=ceilup(x*y)
        return G
    H=next(i for i,k in grid.items() if k==K)
    sub=[i for i in f if i[:2]==(a,b)]
    gram=defaultdict(Counter)
    for t in sub:
        for (s,u,k),m in f[t].items():
            o=orb(diff(u,H) if b else u)
            gram[t,t[3]-s][o]+=m*(up(F(1,k),theta/b) if b else 1)
    for i in sub:
        for j in sub:
            n,m=i[3],j[3]
            for h in range(min(n,m)+1):
                q=rt(sum(x*gram[j,h][u]/size(u) for u,x in gram[i,h].items()))
                G[i[2]+j[2],n+m-2*h]+=ceilup(q*comb(m,h)*comb(n,h)*factorial(h))
    return G
@lru_cache(None)
def fpower(K,kind,key,theta,n):
    if n==0:return {(0,0):1}
    return addp(fpower(K,kind,key,theta,n-1),sig(K,kind,key,theta))
@lru_cache(None)
def abs_g(n):
    t=prod(range(1+n%2,n,2))/mass**(n//2) if n else F(1)
    if n%2:t*=rt(F(2)/F('3.14159')/mass)
    return ceilup(t)
@lru_cache(None)
def gmoment(K,kind,key,theta,n,g,s):
    # E |G0|^g V^(2s) ||F(G)||^(2n), n is even for nonzero b=2,H^*H.
    v=baseV(s)
    z=sum(x*abs_g(i+g)*factorial(d)*v.get((0,d),0) for (i,d),x in fpower(K,kind,key,theta,n).items())
    return F(ceil(z*10**24/F(unit**(n+s+1))),10**24)
def gbound(K,kind,key,theta,n,g,l):
    u=gmoment(K,kind,key,theta,n,g*n,l*n//2)
    return u if l*n%2==0 else rt(u*gmoment(K,kind,key,theta,n,g*n,l*n//2+1))
@lru_cache(None)
def intensity(K,kind,key,theta,g,l,r):
    if not r:
        return F(sig(K,kind,key,theta)[0,0],unit) if not (g or l or key[2] or set(sig(K,kind,key,theta))!={(0,0)}) else None
    step=2 if key[1] and key[2] else 1
    n=step*ceil(1/r/step)
    if n>8:return None
    t=(1-(n-step)*r)/step
    return up(gbound(K,kind,key,theta,n,g,l),t)*up(gbound(K,kind,key,theta,n-step,g,l),r-t)
@lru_cache(None)
def pr(K,kind,key,g,l,i,j):
    a,b,op=key
    A=2*a+i
    B=2*b+j
    vals=[]
    for x,y,w in proposal(A,B):
        theta=y if b else F()
        r=1-x
        z=intensity(K,kind,key,theta,g,l,r)
        if z is None:continue
        vals.append(w*up(F(1,9),y-theta)*z)
    assert vals,(K,kind,key,g,l,i,j)
    return min(vals)
