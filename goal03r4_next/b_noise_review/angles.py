"""Independent expansion in all 144 ordered pairs of physical mode triples."""
from pathlib import Path
import sys
from itertools import permutations,product
from collections import Counter
from math import prod,factorial
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'b_noise'))
import orbit as prior
from orbit import mass,pair,dirichlet,iv,R
iv.dps=45
q=mass.q
J=range(3)
def bases():
    def rep(k):return max(k,tuple(-w for w in k))
    t=((1,0,0),(1,1,0),(-2,-1,0))
    out=set()
    for rot in permutations(J):
        for sign in product([-1,1],repeat=3):
            out.add(tuple(rep(tuple(k[i]*v for i,v in zip(rot,sign))) for k in t))
    assert len(out)==12
    return sorted(out)
tri=bases()
sizes=Counter(k for t in tri for k in t)
assert sorted(Counter(sizes.values()).items())==[(1,12),(2,6),(4,3)]
shell={t[i]:i for t in tri for i in J}
M=[pair.M[j].b for j in pair.I]
cross=[(dirichlet.bound(i)*q[i-1]*q[(i+1)%3]).b for i in J]
assert min(max(cross[j] for j in J if j!=i) for i in J)<R('.842324')
@lru_cache(None)
def K(ids,same):
    items=Counter(ids)
    k=set(shell[z] for z in items)
    if same and len(k)>1:
        fee=min(max(cross[3-i-j] for j in k if j!=i) for i in k)
    else:fee=min(M[i] for i in k)
    return prod(factorial(m) for m in items.values())*fee
def diag(i):
    a=1+pair.beta/(2*q[i])
    return iv.sqrt((8*(a*a*M[i]-a)).b)/a.a
def moments(g,sign):
    p,b=g[:3],g[3:]
    z0=z1=z2=R(0)
    def terms(t):
        return [(p[i]/2,t[:i]+t[i+1:]) for i in J]+[(b[i]/2,(t[i],)) for i in J]
    for t,t2 in product(tri,repeat=2):
        same=t==t2
        share=[i for i in J if t[i]==t2[i]]
        for (l,(x,f)),(m,(y,h)) in product(enumerate(terms(t)),enumerate(terms(t2))):
            c=x*y*K(f+h,same)
            z0+=c
            if same:
                z1+=(5 if min(l,m)>=3 else 2)*c
                z2+=c
        if same:
            for i in J:
                for j,k in product([j for j in J if j!=i],repeat=2):
                    if sign[j]!=sign[k]:continue
                    u,v=3-i-j,3-i-k
                    z1+=3*iv.sqrt(p[j]*p[k]*b[u]*b[v])*K((t[i],t[u],t[v]),True)/2
        if not same and share:
            i,=share
            j,k=[v for v in J if v!=i]
            m=min(M[j],M[k])
            G=p[i]**2*(m+min(m,diag(j).b,diag(k).b))/8
            z2+=G
            z1+=2*G
            for z in (j,k):
                z1+=p[i]*b[z]*K((t[j],t[k],t2[z]),False)/4
                z1+=p[i]*b[z]*K((t[z],t2[j],t2[k]),False)/4
                for w in (j,k):
                    z1+=b[z]*b[w]*K((t[z],t2[w]),False)/4
                    u,v=3-i-z,3-i-w
                    if sign[u]==sign[v]:
                        z1+=iv.sqrt(p[u]*p[v]*b[z]*b[w])*K((t[z],t2[w],t[i]),False)/2
    return tuple(x/144 for x in (z0,z1,z2))
def main():
    assert __debug__
    print('triangles',len(tri),'occupied labels',len(sizes),'normalized pair ceilings',*[float(v.b) for v in cross])
    for k in range(1,5):
        sig=[1 if mass.D(i,k)>0 else -1 for i in J]
        rows=mass.rows(k)
        X=moments(rows,sig)
        Y=prior.components(rows,sig)
        print('accepted, trace, variance, HS, maximum discrepancy',k,*[float(x.b) for x in X],float(max(abs(x-y).b for x,y in zip(X,Y))))
        assert all(abs(x-y)<R('1e-38') for x,y in zip(X,Y))
    prior.W.M.rebase.guard()
if __name__=='__main__':main()
