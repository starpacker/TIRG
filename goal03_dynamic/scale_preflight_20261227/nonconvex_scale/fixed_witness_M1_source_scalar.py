"""Frozen canonical M1 dual source correction on preserved passive sample; diagnostic."""
from quartic_dual_galerkin_correction import *
from functools import lru_cache
def run31(seed=202612270655,n=64):
    t=time.time();Z=np.load(here/'quartic_dual_galerkin_correction.npz');ws=[tuple(int(k)for k in w[:r])for w,r in zip(Z['words'],Z['rank'])];rot=Z['rot'];scales=Z['scales'];cf=np.load(here/'fixed_witness_joint_dual_projection.npz')['M1v']
    @lru_cache(None)
    def raw(w):
       if not w:return {():1.}
       i=w[0];r=w[1:];out=defaultdict(float)
       for u,c in raw(r).items():out[(i,)+u]+=c
       for j,k in enumerate(r):
          if k+i==N-1:
             for u,c in raw(r[:j]+r[j+1:]).items():out[u]-=c/qq[i]
       return out
    p=defaultdict(float)
    for j,w in enumerate(ws):
       for u,a in raw(w).items():p[u]+=a*cf[j]/scales[j]
    rng=np.random.default_rng(seed);X,pr=sample(rng,n);V=-Mehler(3.5).F1C(X,8);res=np.zeros(n)
    for r in [1,3,5,7]:
       ww=[w for w in p if len(w)==r];z=np.array(ww);coef=np.array([p[w]for w in ww])
       for s in range(0,len(z),128):
          w=z[s:s+128];co=coef[s:s+128];a=np.zeros((n,len(w)))
          for g in rot:
             ix=g[w];x=X[:,ix];v=V[:,ix];d=sum(v[:,:,k]*np.prod(x[:,:,[l for l in range(r)if l!=k]],axis=-1)for k in range(r));a+=d.real/48
          res+=a@co
    old=np.load(here/f'quartic_dual_source_replay_{seed}.npz')['combined']@np.load(here/'fixed_witness_joint_dual_projection.npz')['d'];both=old+res
    def info(x):return dict(mean=float(x.mean()),SE=float(x.std(ddof=1)/np.sqrt(n)),RMS=float(np.sqrt(np.mean(x*x))))
    out=dict(scope='preserved passive Gibbs scalar dual source correction diagnostic, not population',seed=seed,n=n,proposals=pr,M0=info(old),M1=info(res),combined=info(both),elapsed=time.time()-t)
    (here/'fixed_witness_M1_source_scalar.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run31()
