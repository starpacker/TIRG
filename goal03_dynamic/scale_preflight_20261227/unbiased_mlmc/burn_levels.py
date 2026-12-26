"""Short nested burn alignment development: no stationarity claim."""
from implicit_exp_mlmc import *
import implicit_exp_mlmc as imp
from fast_defect import fast
imp.defect=fast
outdir=Path(__file__).resolve().parent
def run(seed,n=8,dt=.008,lev=4):
    dat=np.load(outdir.parent/'mass_tangent_development'/f'init_{seed}.npz')
    X0=dat['X'][:,:n].copy();H0=dat['H'][:,:n].copy()
    rng=np.random.default_rng(seed+8100);start=time.time()
    T=np.arange(1,lev+1)*.4;L=np.round(T/dt).astype(int);states={};stats=np.zeros((lev,3))
    for j in range(-L[-1],0):
        for i in range(lev):
            if j==-L[i]:states[i]=(X0.copy(),H0.copy())
        z=realnoise(rng,n)
        for i,(X,H) in list(states.items()):
            Y,J,m,hp,xp,it,ex,ez=imp.imp_step(X,H,z,dt,tol=dt**3)
            stats[i]=np.maximum(stats[i],[it,ex,ez]);states[i]=(Y,J)
        if (j+1)%50==0:print(seed,j+1,time.time()-start,flush=True)
    X=np.stack([states[i][0]for i in range(lev)]);H=np.stack([states[i][1]for i in range(lev)])
    dx=np.mean(np.sum(abs(X[1:]-X[:-1])**2,axis=-1),axis=(1,2));dh=np.mean(np.sum(abs(H[1:]-H[:-1])**2,axis=-1),axis=(1,2))
    # Shared identical movie Brownian innovations across each burn length.
    pol=[np.zeros((6,3,n,7))for _ in range(lev)];edges=None;mdt=.002
    for j in range(round(.016/mdt)):
        if j%round(.004/mdt)==0:edges=[np.moveaxis(centered(*states[i]),-2,0)for i in range(lev)]
        z=realnoise(rng,n)
        for i,(X,H) in list(states.items()):
            Y,J,m,hp,xp,it,ex,ez=imp.imp_step(X,H,z,mdt,tol=mdt**3)
            pol[i]+=increment_control(X,H,Y,J,m,hp,xp,mdt,*edges[i])
            states[i]=(Y,J)
    V=np.stack([process(p)for p in pol]);dif=V[1:]-V[:-1]
    ret=dict(scope='archived finite-burn starts, coupled extra burn levels of actual implicit-exp scheme; NOT stationary or continuum convergence',seed=seed,n=n,burn=T.tolist(),burn_dt=dt,movie_dt=mdt,state_diff2=dx.tolist(),tangent_diff2=dh.tolist(),state_ratio=(dx[:-1]/dx[1:]).tolist(),tangent_ratio=(dh[:-1]/dh[1:]).tolist(),movie_level_second=np.mean(dif*dif,axis=3).tolist(),iterations=stats.tolist(),elapsed=time.time()-start)
    np.savez_compressed(outdir/f'burn_levels_{seed}.npz',values=V,differences=dif);print(json.dumps(ret),flush=True);return ret
if __name__=='__main__':
    out=[]
    for seed in (202612270408,202612270409):
        out.append(run(seed,4));(outdir/'burn_levels.json').write_text(json.dumps(out,indent=2)+'\n')
