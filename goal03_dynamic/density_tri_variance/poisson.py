"""One exact Poisson correction of a three-mode radial polynomial."""
from upper import *
from math import comb
sys.path.insert(0,str(here.parent/'density_phase_audit'))
import expand as ex
def radial(S):
    H=bytes(i for j in S for i in (ex.idx[axes[j]],122-ex.idx[axes[j]]))
    assert ex.least(H)==min(ex.orbit(H))
    P=Counter(ex.column(H,len(H)+2))
    t=sum(ex.Q[i]for i in H)
    assert t==2*sum(q[i]for i in S)
    P[ex.least(H)]+=t
    return {K:v/t for K,v in P.items() if v}
@cache
def weight(K):return ex.mass(K)
def polynomial(S):
    P=Counter()
    for I in product(*(range(n+1)for n in S)):
        m=prod(F(comb(n,j)**2*fac(n-j))/v**(n-j)for n,j,v in zip(S,I,q))
        T=tuple(i for i,j in enumerate(I)for _ in range(j))
        for K,x in (terms(T)if T else {b'':F(1)}).items():P[K]+=m*x
    return P
terms=cache(radial)
def polynomials():
    return {S:polynomial(S)for S in product(range(3),repeat=3)if 1<=sum(S)<=4}
def table():
    P=polynomials()
    Z={}
    for K,A in P.items():
        for J,B in P.items():
            Z[K,J]=sum(v*B.get(k,0)*weight(k)for k,v in A.items()if k and k in B)
    assert all(x==Z[j,k]for (k,j),x in Z.items())
    return P,Z
def run():
    P,Z=table()
    return {'powers':list(map(list,P)),'gbasis':[len(A)for A in P.values()],
            'means':[str(A[b''])for A in P.values()],
            'gram':[[str(Z[i,j])for j in P]for i in P]}
if __name__=='__main__':
    v=run(); f=here/'extended.json'
    print(v['gbasis'])
    if '--store'in sys.argv:
        with f.open('x')as t:json.dump(v,t,indent=1);t.write('\n')
    else:assert v==json.loads(f.read_bytes())
