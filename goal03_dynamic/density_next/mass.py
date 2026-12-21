"""Signed, total-variation and reverse-endpoint costs. No estimate of the unpaid histories."""
from tree import *
@cache
def exp0(t):
    assert abs(t)<=6*D
    k=F(t,D)
    a=F(1)
    for j in range(96,0,-1):a=1+a*k/j
    assert 729*F(6**97,fac(97))<F(1,S)
    return (a*S)//1
S=10**42;N=32
from math import ceil,lcm
M=lcm(*(comb(N,i)for i in range(N+1)))
@cache
def shape0(b,l):
    assert abs(b)*10<=11*D and l in (0,1)
    p=[F()]*l+[F(1)]
    for j in range(1,N-l+1):p.append(p[-1]*F(b,D*j))
    out=[]
    for j in range(N+1):
        out.append((sum(p[r]*F(comb(j,r),comb(N,r))for r in range(j+1))*S)//1)
    return out,4*abs(p[-1])*F(abs(b),D*(N-l+1))
def interval(a,h,k):
    return (a//h-F(k))/S,-((-a)//h-F(k))/S
def pair(v):return list(map(str,v))
def signed(P):
    # Exact exponential-polynomial integration in u.
    a=Counter()
    for (t,b,n),v in P.items():
        if b==0:a[t]+=v/(n+1)
        else:
            m=v*F(D,b)
            for j in range(n,-1,-1):
                a[t+b]+=m
                if not j:a[t]-=m
                m*=-j*F(D,b)
    w=sum(exp0(t)*v for t,v in a.items())
    return interval(w,1,ceil(sum(2*abs(v)for v in a.values())))
def variation(P):
    v=[0]*(N+1)
    e=F()
    for (t,b,n),x in P.items():
        y,err=shape0(b,n)
        h=(x*S//1)*exp0(t)
        for j,k in enumerate(y):v[j]+=k*h
        # exp(t/D)<729, exp(b/D)<4 and the shape Bernstein magnitudes <4.
        e+=abs(x)*729*(err+F(1,S))+(2*abs(x)+731)*F(4,S)
    signed0=signed(P)
    assert signed0[0]-e<=F(sum(v),S**3*(N+1))<=signed0[1]+e
    hi=(sum(map(abs,v))/(F(S**3)*(N+1)))+e
    return hi
def fmt(x):
    s=str(abs(x)).zfill(28)
    return ('-' if x<0 else '')+s[:-27]+'.'+s[-27:]
def enclose(v):return [fmt(v[0]*10**27//1),fmt(ceil(v[1]*10**27))]
def report():
    a,checks=raw()
    groups=defaultdict(Counter)
    marked=defaultdict(Counter)
    allstatic=defaultdict(Counter)
    stats=defaultdict(Counter)
    for (name,p,obs,end),P in a.items():
        g=stats[name]
        g['cells']+=1
        g['monomials']+=len(P)
        g['tv']+=variation(P)
        # Negative t, b from the stationary reduction of each earlier raw slot.
        t=-sum((p-r)*q(k)for k,r in obs)
        b=-sum(q(k) for k,r in obs)
        key=tuple(sorted(end+tuple(k for k,r in obs)))
        move(groups[name],P,1)
        move(marked[name,key],P,1,t,b)
        move(allstatic[key],P,1,t,b)
    out={}
    def print0(D):return {str(k):enclose(signed(v))for k,v in sorted(D.items())}
    for name,g in sorted(stats.items()):
        out[name]=dict(schedules=checks[name],cells=g['cells'],monomials=g['monomials'],
          integrated=enclose(signed(groups[name])),variation_upper=fmt(ceil(g['tv']*10**27)),
          endpoint=print0({key:v for (j,key),v in marked.items()if j==name}))
    return dict(unit='physical',trees=out,total_endpoint=print0(allstatic))
if __name__=='__main__':
    print(json.dumps(report(),indent=1))
