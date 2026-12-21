"""Current visible flow by disjoint rotations; no ellipticity or change of camera."""
from fractions import Fraction as F
from math import prod,ceil
from collections import Counter,defaultdict
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_visible_flow'))
from visible import K,minus,neg,u2,dec,up,root,sig,load
def geometry(camera):
    L=[(1,0,0),(1,1,0),(1,2,0)if camera=='A'else(2,1,0)]
    L.extend([t[::-1]for t in L])
    L.extend(list(map(neg,L)))
    assert len(set(L))==12
    e=Counter();s=Counter();ho=defaultdict(dict);oo=Counter()
    for k in L:
        for p in K:
            q=minus(k,p)
            if q not in K:continue
            t=u2(k,p,q)
            if not t:continue
            if p not in L and q not in L:
                e[k]+=2*t
                s[p]+=t
            elif p in L and q not in L:
                j=L.index(p)%6
                ho[q][k,j]=ho[q].get((k,j),F())+4*t
            elif p in L and q in L:
                i,j,m=[L.index(z)%6 for z in (k,p,q)]
                assert len({i,j,m})==3 and i//3==j//3==m//3
                oo[i,min(j,m),max(j,m)]+=2*t
    assert (not oo)==(camera=='A')
    return L,e,max(s.values()),ho,oo
def schur(L,ho,shell):
    G=Counter()
    for T in ho.values():
        h={(k,j):F(ceil(10**10*shell[L.index(k)%3]*root(w)),10**10) for (k,j),w in T.items()}
        d=sum(h.values())
        for (k,j),w in T.items():
            G[k,j]+=d*w/h[k,j]
    assert all(G[k,j]==G[neg(k),j]for k in L[:6]for j in range(6))
    return G
def row(L,G,k):
    # Round up to distinct positive means.
    a=sorted(ceil(G[k,j]*10**9)for j in range(6)if G[k,j])
    for i in range(1,len(a)):a[i]=max(a[i],a[i-1]+1)
    return [F(t,10**9) for t in a]
def estimate(a,x):
    import math
    a=list(map(float,a))
    w1=w2=0.
    for t in a:
        y=prod(t/(t-u) for u in a if u!=t)*math.exp(-float(x)/t)
        w1+=t*y;w2+=2*t*t*y
    return w1,w2
def pilot(camera):
    L,e,s,ho,oo=geometry(camera)
    best=(99,)
    for b in range(3,17):
        for c in range(2,15):
            h=[F(10),F(b),F(c)]
            G=schur(L,ho,h)
            rows=[row(L,G,k)for k in L[:6]]
            for j in range(360,751,3):
                v=F(j,10000)
                C=24*float(s/v)**.5+48*float(s/v)
                if C>6:continue
                D=[estimate(a,v-e[k])for k,a in zip(L,rows)]
                u=float(v*sig**2)+(max(16,12+C)*sum(t for t,y in D)+3*sum(y for t,y in D)/float(v))/16
                best=min(best,(u,j,b,c))
    return best
if __name__=='__main__'and '--pilot'in sys.argv:
    for camera in 'AB':print(camera,pilot(camera),flush=True)
