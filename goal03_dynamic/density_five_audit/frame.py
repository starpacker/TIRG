"""Reassemble the actual 2,979 histories by quadrature in their original time intervals."""
from ledger import *
import numpy as np
import sys
sys.path.insert(0,str(here.parent/'density_five'))
import time5 as t
from math import comb,fsum
@cache
def damp(x):return (D(x)/250000).exp()
def value(row,u):
    # Independent direct quadrature of the old (pre-forward) kernel.
    a=Counter()
    for (x,b,n),v in row.items():
        a[b,n]+=dec(v)*damp(x)
    return np.array([fsum(float(v)*float(np.exp(b*s/250000))*s**n for (b,n),v in a.items())for s in u])
def empirical(x,b,w):
    return sum(v*comb(32,j)*w**j*(1-w)**(32-j)for j,v in enumerate(x))/10**28
def verify():
    _,_,old=t.endpoint()
    records=read('packet')
    grid=[0.,.25,.5,.75,1.]
    z,wt=np.polynomial.legendre.leggauss(12)
    z=(z+1)/2
    wt=wt/2
    physical=defaultdict(Counter)
    merged=defaultdict(set)
    memo={}
    for (kind,j,label),channels in old.items():
        i,=[q(x)for x,r in label if r==-2]
        k,=[x for x,r in label if r==-3]
        obs=[(x,r)for x,r in label if r>=-1]
        # A single frequency-to-root assignment must work simultaneously.
        assert sorted(q(x)for x,r in label)==sorted(Q)
        assert t.canonical(tuple((m[q(a)],r)for a,r in label))==label
        pos=sorted({r for a,r in obs if r>0})
        R=i+sum(q(a)for a,r in obs if r==0)
        assert len(pos)<=1
        for l in range(j+1):
            mark=i,tuple(sorted((q(a),r)for a,r in obs if 0<=r<=l)),l
            # In a merged middle frame, both the normalized y density and
            # the surviving earlier integer must be identical.
            merged[mark].add((R,pos[0])if pos and pos[0]<=l else None)
            for g0,w in enumerate(grid):
                low=w if l==j else 0.
                u=low+(1-low)*z
                x=j+u[:,None]
                if pos:
                    ell=pos[0]
                    cut=min(1,ell-l-w) if l<ell else 1
                    y=z[None,:]*cut
                    density=wt[None,:]*cut*R/250000*np.exp(-R*y/250000)/(-np.expm1(-R/250000))
                    time=l+w+(y if l<ell else 0.)
                else:
                    time=l+w
                    density=1.
                for de,row in channels.items():
                    if (id(row),low)not in memo:memo[id(row),low]=value(row,u)
                    initial=memo[id(row),low]
                    base=initial[:,None]*wt[:,None]*density*(1-low)/250
                    for rank in (1,3,5):
                        # One common full word per detuning.
                        v=(q(k)+de+(rank-1)*2974)*(x-time)
                        for a,s in obs:
                            if s<0 or s>l:v=v+q(a)*((x if s<0 else s)-time)
                        physical[mark][q(k),de,rank,0,g0]+=np.sum(base*np.exp(-v/250000))
                        for a,s in obs:
                            if 0<=s<=l:continue
                            b=tuple(k0+a0 for k0,a0 in zip(k,a))
                            if b==zero or q(b)>83974 or q(b)+q(a)+2974-q(k)!=de:continue
                            # For the opposite pair use the covariance at its true time stop.
                            bstop=x if s<0 else s
                            u0=v-q(a)*(x-time)-q(a)*(bstop-time)+q(a)*(x-bstop)
                            physical[mark][q(k),de,rank,q(a),g0]+=np.sum(base*np.exp(-u0/250000))
    assert all(len(z0)==1 for z0 in merged.values())
    targets={(i,tuple(map(tuple,e)),j):rows for (i,e,j),rows in records['pieces']}
    assert set(physical)==set(targets)
    err=0.
    total=0
    missing=0
    for tag,rows in targets.items():
        actual=physical[tag]
        for key,vals,ee in rows:
            for g0,w in enumerate(grid):
                diff=abs(empirical(vals,ee,w)-actual.pop((*key,g0)))
                err=max(diff,err)
                total+=1
        missing+=len(actual)
        if actual:err=max(err,max(map(abs,actual.values())))
    assert err<1e-13
    return dict(rows=total//len(grid),frames=len(targets),checks=total,zero_candidates=missing,max_abs=float(err))
if __name__=='__main__':print(json.dumps(verify(),indent=1))
