"""Fixed archived finite-burn start: coupled movie timestep variance and implicit solver audit."""
from implicit_exp_mlmc import *
import implicit_exp_mlmc as imp
from fast_defect import fast
imp.defect=fast

def levels(seed,n=16,levels=5,h0=.004):
    dat=np.load(here.parent/'mass_tangent_development'/f'init_{seed}.npz')
    X=dat['X'][:,:n].copy();H=dat['H'][:,:n].copy()
    rng=np.random.default_rng(seed+8000);start=time.time()
    ds=np.array([h0/2**i for i in range(levels)]);fine=ds[-1];mul=np.round(ds/fine).astype(int)
    T=round(.016/fine);states=[(X.copy(),H.copy())for _ in range(levels)]
    acc=[np.zeros_like(X[0])for _ in range(levels)]
    af,bf,cf=kernels(fine);stat=np.zeros((levels,4));pol=[np.zeros((6,3,n,7))for _ in range(levels)]
    edges={};rawmovie=[[X.copy(),H.copy()]for _ in range(levels)]
    for j in range(T):
        z=realnoise(rng,n)
        for i in range(levels):
            acc[i]=af*acc[i]+cf*z
            if (j+1)%mul[i]:continue
            X,H=states[i];dt=ds[i];a,b,c=kernels(dt);zi=acc[i]/c;acc[i].fill(0)
            if (j+1-mul[i])%round(.004/fine)==0:edges[i]=np.moveaxis(centered(X,H),-2,0)
            Y,J,m,hp,xp,it,ex,ez=imp.imp_step(X,H,zi,dt,tol=dt**3)
            stat[i,0]=max(stat[i,0],it);stat[i,1]=max(stat[i,1],ex);stat[i,2]=max(stat[i,2],ez);stat[i,3]=max(stat[i,3],np.max(np.linalg.norm(Y,axis=-1)))
            pol[i]+=increment_control(X,H,Y,J,m,hp,xp,dt,*edges[i])
            states[i]=(Y,J)
        if (j+1)%round(.004/fine)==0:print(seed,'movie frame',round((j+1)*fine,4),time.time()-start,flush=True)
    V=np.stack([process(p)for p in pol],axis=0)
    W=np.concatenate([V[:1],V[1:]-V[:-1]],axis=0)
    second=np.mean(W*W,axis=3);var=W.var(axis=3,ddof=1)
    # values shape levels,policy6,raw/even control 2,sample,5 features.
    ratios=second[1:-1]/np.maximum(second[2:],1e-300)
    out=dict(scope='actual nonlinear original physical drift; linearly exact implicit-exp movie levels from same archived finite-burn start, not stationary/continuum certificate',seed=seed,n=n,dt=ds.tolist(),second=second.tolist(),variance=var.tolist(),second_ratio_coarse_to_fine=ratios.tolist(),iteration_stats=stat.tolist(),means=V.mean(axis=3).tolist(),elapsed=time.time()-start)
    np.savez_compressed(here/f'movie_levels_{seed}.npz',values=V,differences=W,stats=stat)
    print(json.dumps(out),flush=True);return out
if __name__=='__main__':
    out=[]
    for seed in (202612270408,202612270409):
        out.append(levels(seed,16,5,.004));(here/'movie_levels.json').write_text(json.dumps(out,indent=2)+'\n')
