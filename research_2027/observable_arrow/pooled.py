"""Pool lattice-equivalent positions for the two-reading inverse on periodic grids.
The only required geometry data are the residual displacement classes.
"""
from itertools import product
import numpy as np
from pair import recover


def groups(d,side):
    """All hypercubic axes have the same periodic length, >=3."""
    if d<1 or side<3 or side!=int(side):
        raise ValueError("expected positive dimension and side length at least 3")
    sites=np.vstack([np.zeros((1,d),int),np.eye(d,dtype=int),-np.eye(d,dtype=int)])
    classes={}
    for i,j in product(range(len(sites)),repeat=2):
        r=abs(sites[i]-sites[j])
        tag=tuple(sorted(np.minimum(r,side-r)))
        classes.setdefault(tag,[]).append((i,j))
    # Each tensor is the sum over the original pairs, not an average.
    c=np.zeros((len(sites),3))
    c[0]=[1,2*d,1]
    c[1:,1]=-1
    return {tag:sum(np.outer(c[i],c[j]) for i,j in pairs)
            for tag,pairs in classes.items()}


def obs(y,z,coeff,sigma):
    """Rows for the first and third harmonics at the two mirrored settings."""
    def rows(v):
        return np.column_stack((v,v,4/3*(v**3-3*sigma**2*v)))
    A=rows(y)
    B=rows(z)
    L,R=np.triu_indices(3)
    m=coeff[L,R]*(A[:,L]*B[:,R]+A[:,R]*B[:,L])/np.sqrt(3.)
    return m


def pooled_moments(strata,d,side,h,sigma,weights=None):
    """Keys (dynamic_boolean, displacement_tuple), values arrays [t,y,z].
    Sample sizes can be unequal. Dynamic within-stratum times are uniform (0,h).
    """
    if not (h>0 and sigma>0 and np.isfinite([h,sigma]).all()):
        raise ValueError("time and noise must be positive and finite")
    co=groups(d,side)
    if set(strata)!=set(product((False,True),co)):
        raise ValueError("one stratum needed per time group and displacement class")
    G=np.zeros(6)
    M=np.zeros((4,6))
    for key,records in strata.items():
        dyn,tag=key
        a=np.asarray(records,float)
        if a.ndim!=2 or a.shape[1]!=3 or not len(a) or not np.isfinite(a).all():
            raise ValueError("need finite rows t,y,z")
        t,y,z=a.T
        if np.any(t<0) or np.any(t>h) or np.any((t>0)!=dyn):
            raise ValueError("bad time stratum")
        w=np.ones(len(t)) if weights is None else np.asarray(weights[key],float)
        if w.shape!=t.shape or not np.isfinite(w).all() or w.min()<0 or w.sum()<=0:
            raise ValueError("bad weights")
        W=obs(y,z,co[tag],sigma)
        if dyn:
            M+=np.array([((w/w.sum())*(t/h)**p)@W for p in range(4)])
        else:
            G+=(w/w.sum())@W
    return G,M


def solve(G,M,d,h,**limits):
    def unpack(x):
        a=np.zeros((3,3))
        L,R=np.triu_indices(3)
        a[L,R]=a[R,L]=x
        return a
    X,Y,Z,U=map(unpack,M)
    rows=[(X-2*Y+Z,-2*X+2*Y,2*X,1.,-2.),
          (Y-2*Z+U,X-4*Y+3*Z,-4*X+6*Y,0.,1.)]
    return recover(unpack(G),rows,d,h,**limits)


def estimate(strata,d,side,h,sigma,**limits):
    return solve(*pooled_moments(strata,d,side,h,sigma),d,h,**limits)
