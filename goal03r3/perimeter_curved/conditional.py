"""One deterministic cut m per layer, optimized at a coarser set of radii."""
import numpy as np
from fractions import Fraction as F
from math import ceil
from scipy.special import ndtr
def improve(mod,curve,old,supp):
    S,R,P,W,M=mod.S,mod.R,mod.P,mod.W,mod.M
    T,sf=mod.T,mod.sf
    lift,tail=mod.distance(),mod.lower()
    out=np.zeros_like(old)
    m=np.array([ceil(x*S) for x,p in curve],dtype=np.int64)
    p=np.array([ceil(y*P) for x,y in curve],dtype=np.int64)
    assert (m>0).all() and m.max()<128*S and (p>0).all()
    assert max(P*W,(P+W)*R)<2**63
    limits=np.asarray([ceil(F(T.binomial(int(k),18 if supp else 17))*P*W) for k in sf.ranks],np.int64)
    r=64
    assert R%r==0
    sub=np.arange(R+1,dtype=np.int64)
    y=np.arange(r+1,dtype=np.int64)
    for t in sorted(set(sf.grids[:,0])):
        sel=sf.grids[:,0]==t
        bs=sf.grids[sel,1]
        n=len(bs)
        w=np.stack([mod.weights(int(b*8),supp) for b in bs])
        # Candidate indices only. A poor estimate affects the bound, not the proof.
        z=old[:,sel].reshape(-1,1,1)/1000+.035
        d=t*(y/r)[:,None]-m[None,:]*(1-y/r)[:,None]/S
        objective=ndtr(-z+d[None,:,:]*1.008)-p[None,None,:]/P
        objective[:,d<0]=-1.
        best=objective.argmax(axis=2)
        picks=best[:,(sub*r+R//2)//R]
        cut=m[picks]
        prob=p[picks]
        prob[:,-1]=0
        D0=int(S*t)
        assert D0/S==t
        clocks=(D0*sub[None,:]-cut*(R-sub[None,:]))//R
        assert clocks.max()<=M and (clocks[:,-1]==D0).all()
        active=clocks>=0
        clipped=np.maximum(0,clocks)
        def good(x):
            end=np.maximum(0,x[:,None]-clipped)
            rem=lift[x,None]-lift[end]
            a=np.maximum(0,end-rem//10**6)
            inc=np.where(active,np.maximum(0,tail[a]-prob),0)
            v=inc.reshape(len(sf.ranks),n,R+1)
            return ((v*w[None,:,:]).sum(axis=2,dtype=np.int64)>limits[:,None]).ravel()
        hi=np.full(n*len(sf.ranks),M,np.int64)
        lo=np.zeros_like(hi)
        while (hi-lo).max()>1:
            x=(hi+lo)//2
            ok=good(x)
            hi=np.where(ok,hi,x)
            lo=np.where(ok,x,lo)
        assert good(lo).all()
        out[:,sel]=lo.reshape(len(sf.ranks),n)
    return out
