"""Static combined two-dual source replay on earlier exact passive Gibbs sample.
No new active trajectories; not a strict population expectation."""
from quartic_dual_galerkin_correction import *
from functools import lru_cache
def run11(seed=202612270655,n=64):
    t=time.time();Z=np.load(here/'quartic_dual_galerkin_correction.npz');ws=[tuple(int(k)for k in w[:r])for w,r in zip(Z['words'],Z['rank'])];coef=Z['whitened'];rot=Z['rot'];scales=Z['scales'];p={}
    @lru_cache(None)
    def raw(w):
        if not w:return {():1.}
        i=w[0];r=w[1:];o=defaultdict(float)
        for u,c in raw(r).items():o[(i,)+u]+=c
        for j,k in enumerate(r):
            if k+i==N-1:
                for u,c in raw(r[:j]+r[j+1:]).items():o[u]-=c/qq[i]
        return o
    for j,w in enumerate(ws):
        for u,c in raw(w).items():
            if u not in p:p[u]=np.zeros(coef.shape[1])
            p[u]+=c*coef[j]/scales[j]
    ww=list(p);P=np.array([p[w]for w in ww]);rng=np.random.default_rng(seed);X,pr=sample(rng,n);R1=-Mehler(3.5).F1C(X,8)
    dat=np.zeros((n,len(ww)))
    for r in [1,3,5,7]:
        ids=np.array([j for j,w in enumerate(ww)if len(w)==r]);W=np.array([ww[j]for j in ids])
        for j in range(0,len(ids),128):
            i=ids[j:j+128];w=W[j:j+128];z=np.zeros((n,len(i)))
            for g in rot:
                idx=g[w];x=X[:,idx];v=R1[:,idx];d=sum(v[:,:,k]*np.prod(x[:,:,[l for l in range(r)if l!=k]],axis=-1)for k in range(r))
                z+=d.real/len(rot)
            dat[:,i]=z
    new=dat@P;old=np.load(here/f'quartic_joint_dual_residual_{seed}.npz')['R1gradchi'];both=new+old
    def info(x):
        m=x.mean(0);return dict(mean_norm=float(np.linalg.norm(m)),metric_SE=float(np.sqrt(np.sum(x.var(0,ddof=1))/n)),RMS=float(np.linalg.norm(x)/np.sqrt(n)))
    out=dict(scope='empirical combined stationary source correction from preserved passive Gibbs seed, not strict population mean',seed=seed,n=n,proposals=pr,raw_words=len(ww),old=info(old),new=info(new),combined=info(both),elapsed=time.time()-t)
    (here/'quartic_dual_source_replay.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'quartic_dual_source_replay_{seed}.npz',old=old,new=new,combined=both);print(out,flush=True)
if __name__=='__main__':run11()
