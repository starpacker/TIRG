"""Signed second kernels at fixed (t-y,x-y), with exact Bernstein majorants."""
from kernel2 import *
from math import factorial,comb
from functools import cache
N=18
S=10**32
def pieces():
    alone=defaultdict(Counter)
    middle=defaultdict(Counter)
    for (j,T),H in raw().items():
        for l in range(j+1):
            early=[i for i,r in enumerate(T) if 0<=r<=l]
            R=sum(rates[i] for i in early)
            for n in range(l,j+1):
                late=[i for i,r in enumerate(T) if r<0 or r>n]
                B=sum(rates[i] for i in late)
                A=sum(rates[i] for i,r in enumerate(T) if r<0)
                d=sum(rates[i]*(l-T[i]) for i in early)+sum(rates[i]*((j if T[i]<0 else T[i])-n) for i in late)
                for i in early:
                    for m in late:
                        rem=tuple(sorted((min(e,2),0 if e in early else -1 if e in late else r-l)
                                          for e,r in enumerate(T) if e not in (i,m)))
                        pair='acdd'[i]+'acdd'[m]
                        q=n-l
                        p=j-l
                        if any(r>0 for e,r in rem):
                            assert q>0
                            # v in [0,1]; w in [0,1] or [0,u]
                            f=h*h*F(D*D,B*R)
                            out=middle[pair,rem,p,q]
                            for shift,scale in [(0,f),(-R,-f)]:
                                merge(out,H,scale,shift-d+(B if p>q else 0),-A+(0 if p>q else B))
                                merge(out,H,-scale,shift-d,-A)
                        else:
                            assert R==rates[i]+sum(rates[e] for e,r in rem if r==0)
                            assert B==rates[m]+sum(rates[e] for e,r in rem if r==-1)
                            for (t,b,o),v in H.items():
                                assert not o
                                alone[pair,rem,p,q][t-d,b-A,B,R]+=h*h*v
    return alone,middle

def faces(alone):
    # coordinates s=min(lambda,rho), r=abs(lambda-rho).
    out=defaultdict(Counter)
    for (pair,rem,m,n),table in alone.items():
        for hx in [True,False]:
            # hx iff lambda>rho, x wraps first.
            for i in range(3):
                wx=int(i==2 or i==1 and hx)
                wt=int(i==2 or i==1 and not hx)
                p,q=m-wx,n-wt
                if q<0 or p<q or (p==q and not hx):continue
                C=out[pair,rem,p,q,hx]
                # v limits 0,1-s-r,1-s,1
                lo,hi=[(0,0,0),(1,-1,-1),(1,-1,0),(1,0,0)][i:i+2]
                for (a,b,B,R),f in table.items():
                    if not f:continue
                    slope=b+B-R
                    t=a-b*wx-B*wt
                    u=b+B
                    w=b if hx else B
                    if slope:
                        for (r0,r1,r2),sgn in [(hi,1),(lo,-1)]:
                            C[t+slope*r0,u+slope*r1,w+slope*r2,0]+=f*F(sgn*D,slope)
                    else:
                        C[t,u,w,i+1]+=f
    return out

@cache
def power(u,v,N):
    # Enclose all Bernstein coefficients of the degree-N truncated exponential.
    # Recurrence by degree elevation via Horner, scaled by (N!)^2 D^N.
    result={(0,0):1}
    den=1
    for m in range(1,N+1):
        old=result
        den*=m*(N+1-m)*D
        result={(i,j):den+(i*u*old.get((i-1,j),0)+j*v*old.get((i,j-1),0))
                for i in range(m+1) for j in range(m+1-i)}
    return {k:t*S//den for k,t in result.items()}
@cache
def bary(u,v,z):
    if not z:return power(u,v,N)
    C=power(u,v,N-1)
    # z=1 is the third barycentric coordinate; z=2 is r; z=3 is s.
    return {(i,j):[N-i-j,j,i][z-1]*C.get((i-(z==3),j-(z==2)),0)//N
            for i in range(N+1) for j in range(N+1-i)}

def coefficients(P):
    vals=Counter()
    e=F()
    den=S*k.S
    for (t,u,v,z),f in P.items():
        if not f:continue
        assert abs(t)<=3*D and max(abs(u),abs(v))*2<=D
        n=N-int(bool(z))
        tail=54*F(max(abs(u),abs(v)),D)**(n+1)/factorial(n+1)
        e+=abs(f)*(tail+F(56,S)+F(4,k.S))+F(1,den)
        a=k.exp0(t)*f
        for key,b in bary(u,v,z).items():vals[key]+=(b*a)//1
    return vals,den,e

def triangle(P):
    vals,den,e=coefficients(P)
    q=F(1,den*(N+1)*(N+2))
    m=q*sum(vals.values())
    e/=2
    return m-e,m+e,max(0,abs(m)-e),q*sum(map(abs,vals.values()))+e

def run():
    alone,middle=pieces()
    terms=[]
    total=defaultdict(list)
    joint=defaultdict(lambda:[0,0])
    def charge(w,key,kind):
        pair,rem,p,q,*z=key
        if w[3]==0:return
        terms.append(dict(pair=pair,rem=rem,x=p,t=q,kind=kind,**write(w)))
        total[pair].append(w)
        for i in range(2):
            joint[pair[0]][i]+=w[i]*F(rates['acd'.index(pair[1])],1000)
    for key,P in sorted(middle.items()):
        charge(enclose(P),key,'middle')
    for key,P in sorted(faces(alone).items()):
        charge(triangle(P),key,'x_high' if key[-1] else 't_high')
    ref=json.loads((here/'kernels.json').read_bytes())
    for a in 'acd':
        v=list(map(F,ref['plain'][a]['signed']))
        w=list(map(F,ref['forward'][a]['signed']))
        k.intersect(joint[a],[v[0]-w[1],v[1]-w[0]])
    return dict(orders=N,compressed=len(terms),by_pair={k:write(totals(v)) for k,v in sorted(total.items())},
                sum_variation_upper=k.fmt(sum(totals(v)[3] for v in total.values()),True),rows=terms)
if __name__=='__main__':print(json.dumps(run(),indent=2))
