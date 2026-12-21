"""Exact Wick moments of spatial cubic and norm of nonzero quadratic projection."""
from graphs import (graphs,matchings,first,pairs,add,G,W,lcm,prod,factorial,comb,F,json)
from itertools import permutations

def ordered(E,n):
    def candidate(P):
        path=tuple(sorted((min(P[a],P[b]),max(P[a],P[b])) for a,b in E))
        incoming=tuple(sum(b==i for a,b in path) for i in range(1,n-1))
        if all(i in (1,2) for i in incoming):
            return incoming,path
        return (),()
    order,edges=max(candidate(P) for P in permutations(range(n)))
    assert edges
    return edges

def flow(E,n):
    # Direct the edges towards the larger endpoint. Each new vertex receives
    # either one input and chooses an ordered output pair, or two inputs and
    # sends out their sum. The final vertex closes automatically.
    E=ordered(E,n)
    slots=[0]*len(E)
    pm=matchings(E,n)
    plans=[]
    for u in range(1,n-1):
        ind=[i for i,(a,b) in enumerate(E) if b==u]
        out=[i for i,(a,b) in enumerate(E) if a==u]
        assert len(ind)+len(out)==3
        plans.append((ind,out))
    assert sum(b==n-1 for a,b in E)==3
    def traverse(t):
        if t==len(plans):
            v=prod(G[k] for k in slots)
            marked=sum(prod(W[slots[i]] for i in m) for m in pm)
            return v,v*marked,1
        ind,out=plans[t]
        if len(ind)==2:
            a,b=ind
            k=add[slots[a]][slots[b]]
            if k<0:return 0,0,0
            slots[out[0]]=k
            return traverse(t+1)
        assert len(ind)==1
        a,b=out
        c=d=e=0
        for i,j in pairs[slots[ind[0]]]:
            slots[a],slots[b]=i,j
            p,q,r=traverse(t+1)
            c+=p;d+=q;e+=r
        return c,d,e
    X=Y=Z=0
    for i,j,k,m in first:
        slots[0:3]=(i,j,k)
        p,q,r=traverse(0)
        X+=p*m
        Y+=q*m
        Z+=r*m
    return X,Y,Z,len(pm)


def root(x,p,digits=18):
    m=10**digits
    b=round(float(x)**(1/p)*m)
    t=x.numerator*m**p
    s=x.denominator
    while s*b**p<t:b+=1
    while s*(b-1)**p>=t:b-=1
    assert s*(b-1)**p<t<=s*b**p
    return str(b//m)+'.'+str(b%m).zfill(digits)


def compute(nmax=6,calc=flow):
    cumulants={}
    moments={0:(F(1),F(1))}
    report={}
    for n in range(2,nmax+1,2):
        diagrams=[]
        c=d=F()
        for E,(a,aut) in graphs(n):
            x,y,count,matches=calc(E,n)
            scale=F(500,lcm)**len(E)
            b=a*6**n*x*scale
            f=a*2**n*y*scale/500**(n//2)
            assert (a*6**n).denominator==(a*2**n*matches).denominator==1
            c+=b
            d+=f
            diagrams.append(dict(edges=E,aut=aut,matchings=matches,flows=count,
                                 cubic=str(b),marked=str(f)))
        cumulants[n]=c,d
        moments[n]=tuple(sum(comb(n-1,k-1)*cumulants[k][i]*moments[n-k][i]
                             for k in range(2,n+1,2)) for i in range(2))
        C,V=moments[n]
        P=V/prod(range(1,n,2))
        report[n]=dict(cubic_upper=root(C,n),projection_upper=root(P,n),
                       cubic_moment=str(C),projection_moment=str(P),graphs=diagrams)
    return report


if __name__=='__main__':
    assert __debug__
    print(json.dumps(compute(),indent=1))
