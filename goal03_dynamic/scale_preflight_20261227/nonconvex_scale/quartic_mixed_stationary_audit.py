"""Independent full-drift scalar Wick stationary audit of joint Gaussian cross control.
Auxiliary only. Compare forward-only stationary perturbation to adjoint split."""
import quartic_gaussian_weak_response as G
from quartic_first_skew_conditional import SkewConditional
from physical_quartic_batch_tangent import Basis,c
from quartic_cross_conditional_full import FullCross
from functools import lru_cache
from itertools import combinations
from collections import defaultdict
import numpy as np,json,time
from pathlib import Path
from multiprocessing import Pool
here=Path(__file__).resolve().parent
@lru_cache(maxsize=150000)
def BC(w,lim):
    out=defaultdict(float)
    for i,k in enumerate(w):
        rem=w[:i]+w[i+1:]
        if k==G.i0 and len(rem)<=lim:out[rem]+=float(np.dot(G.K-c/2,G.v)-c)
        for j in range(min(2,len(rem))+1):
            if len(w)+1-2*j>lim:continue
            for sel in combinations(range(len(rem)),j):
                tar=G.keys[k]
                for a in sel:tar=G.add(tar,G.keys[rem[a]])
                ext=tuple(rem[a]for a in range(len(rem))if a not in sel)
                pref=(1 if j==0 else 2)*float(np.prod([G.v[rem[a]]for a in sel]))
                if j==0:opts=G.pairs(tar)
                elif j==1:
                    z=G.ks.get(tar,-1);opts=(((z,),1),)if z>=0 else ()
                else:opts=(((),1),)if tar==(0,0,0)else ()
                for p,m in opts:
                    full=p+tuple(G.N-1-rem[a]for a in sel);co=(sum(G.K[a]for a in full)-G.K[k]-c)/2
                    if co:out[tuple(sorted(p+ext))]+=pref*m*co
    return tuple((a,z)for a,z in out.items()if abs(z)>1e-20)
G.B=BC
@lru_cache(None)
def raw1(w):
    # raw monomial -> normal-ordered monomial + pair contractions; each pairing once.
    if not w:return 0.
    def descend(w,unpaired):
        if not w:return G.stationary(tuple(sorted(unpaired)),1)
        k=w[0];r=w[1:];z=descend(r,unpaired+(k,))
        for j,l in enumerate(r):
            if k+l==G.N-1:z+=G.v[k]*descend(r[:j]+r[j+1:],unpaired)
        return z
    return descend(w,())
def worker(row):
    i,o=row;return i,G.signed(o)
def run():
    t=time.time();bs=Basis();sk=SkewConditional(bs);cross=FullCross()
    hmean=np.array([raw1(w)for w in sk.ws])@sk.U
    adj=2*(hmean+cross.const)
    # direct stationary forward drift with independent recurrence, not mixed operator.
    orbits=[tuple((tuple(k),j)for k,j in o)for o in bs.orbits]
    with Pool(6) as p:
        results=list(p.imap_unordered(worker,enumerate(orbits),chunksize=4))
    direct=np.array([v for _,v in sorted(results)])
    err=adj-direct
    Q=np.load(here/'quartic_camera_stationarity_metric.npz')['metric']
    norm=lambda v:float(np.sqrt(max(0,v@Q@v)))
    # Also inspect the previously invalid earliest-gap conditional constant. A stationary
    # mean is insensitive to this gap for reference OU, so pointwise gap audit still needed.
    out=dict(scope='independent full auxiliary Gaussian stationary weak response; not physical coefficient',count=len(adj),adjoint_norm=norm(adj),direct_norm=norm(direct),metric_difference=norm(err),max_abs_difference=float(np.max(abs(err))),h_term_norm=norm(2*hmean),cross_term_norm=norm(2*cross.const),elapsed=time.time()-t,rows=[dict(i=i,adjoint=float(x),direct=float(y))for i,(x,y) in enumerate(zip(adj,direct))])
    (here/'quartic_mixed_stationary_audit.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k!='rows'},flush=True)
if __name__=='__main__':run()
