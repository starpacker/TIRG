"""Remove the exact Gaussian contractions inside the commutator probe."""
from commute import *
from functools import lru_cache
@lru_cache(None)
def tensor(j):
    H=np.zeros((123,123,123),np.float64)
    r=triangles[j]
    for a,b,c in permutations(range(3)):
        np.add.at(H,(r[:,a],r[:,b],r[:,c]),1./len(r))
    return H
def cross(m,j):
    M=m[:,ix]
    A=covectors(m,m,j)
    out=diff(M,M,A[:,122-ix])
    H=tensor(j)
    for i,l in combinations(range(4),2):
        sel=subset[:11,i]&subset[:11,l]
        if not sel.any():continue
        v=H[122-ix[:,min(i,2)],122-ix[:,min(l,2)]]
        z=m@v.T
        for n in np.flatnonzero(sel):
            f=2*h*z
            for u in np.flatnonzero(subset[n]):
                if u!=l and u!=i:
                    f=f*M[:,:,min(u,2)]
            out[:,:,n]+=f
    return out
def improved(x,y,m,P,Y,g0,J,g,r,wt,re,ro,ratio,*_):
    z=correction(x,y,m,P,Y,g0,J,g,r,wt,re,ro,ratio)
    for j in range(len(triangles)):
        M=covectors(m,y,j)
        d=diff(Y,Y,M[:,122-ix])
        z[2*j]+=2*h*lam[:11]*(ratio[:,None,None]*d-cross(m,j))
    return z
if __name__=='__main__':
    pth=Path(__file__).with_name('variance.npz')
    if not pth.exists():np.savez(pth,z=calc(extra=improved))
    check(np.load(pth)['z'])
