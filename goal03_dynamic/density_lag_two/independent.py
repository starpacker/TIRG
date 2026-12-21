"""Independently sum ordered cubic forces with exactly one old contraction."""
from exchange import *
from itertools import product
from fractions import Fraction as R
def tests(dll,E):
    k=z.neg(z.total(E))
    K=idx[k];zero=idx[(0,0,0)]
    raw=[(K,zero,zero,zero,zero,zero),(K,zero,0,0,122,122),
         (K,zero,K,122-K,3,119),(K,zero,zero,zero,29,93)]
    # Cartesian raw orientations, exactly one representative per source.
    G=sym[list(f.stab(E))]
    def orbit(H):return {tuple(sorted(int(g[h])for h in H))for g in G}
    H=sorted(set(min(orbit(h))for h in raw))
    v=np.array([[i+1,(-1)**i]for i in range(len(H))],float)
    names=encode(np.asarray(H,np.uint64))
    a=erase(dll,E,2,[(names,v)],2048)
    visits,t,g=restore(dll,a,2,18000)
    coords=defaultdict(lambda:[R(),R()])
    for u,X in zip(H,v.astype(int)):
        rot=orbit(u)
        for h in rot:
            for i,j in product(range(6),repeat=2):
                if i==j:continue
                # choose which of 3 new slots contracts, then enumerate the other two in order
                p=f.ix[h[i]]+f.ix[h[j]]
                for r in range(123):
                    l=idx.get(tuple(p-f.ix[r]))
                    if l is None:continue
                    target=tuple(sorted([a for b,a in enumerate(h)if b not in [i,j]]+[r,l]))
                    for j0,x in enumerate(X):
                        coords[target][j0]-=R(3*1000*int(x),6*len(rot)*int(q[h[j]]))
    merged=defaultdict(lambda:[R(),R()])
    gram=[[R(),R()],[R(),R()]]
    for h,V in coords.items():
        rep=min(orbit(h))
        wt=prod(R(factorial(n)*1000**n,int(q[j])**n)for j,n in Counter(h).items())
        for j in range(2):
            merged[rep][j]+=V[j]
            for k in range(2):gram[j][k]+=V[j]*V[k]*wt
    assert len(merged)==t.used
    Y=np.array([merged[tuple(h)]for h in digest(t.x[:t.used],6)],float)
    np.testing.assert_allclose(Y,t.z[:t.used],rtol=2e-13,atol=3e-15)
    np.testing.assert_allclose(np.asarray(gram,float),g,rtol=2e-13,atol=3e-15)
    return dict(rows=len(H),survivors=a.used,visits=visits,outputs=t.used,oriented=len(coords),
                maximum=float(np.max(abs(Y-t.z[:t.used]))),matrix=[[str(x)for x in t0]for t0 in gram])
if __name__=='__main__':
    with lib()as dll:values={code(E):tests(dll,E)for E in groups()if len(E)==2}
    print(json.dumps(values,indent=1))
