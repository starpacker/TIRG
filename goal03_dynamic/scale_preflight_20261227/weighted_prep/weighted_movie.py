"""Original physical finite-step movie from weighted ν3 comparison prep; not stationary certificate."""
import sys,json,time,os
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'unbiased_mlmc'))
from prep_mass_transport import transported
from prep_weights import gamma,weights,sample_reciprocal
import implicit_exp_mlmc as imp
from fast_defect import fast
from implicit_exp_mlmc import centered,increment_control,merge,realnoise,q,K
imp.defect=fast

def run(seed,n=16,dt=.002):
    rng=np.random.default_rng(seed);start=time.time();Y=gamma(rng,n);W=weights(Y);X,H,S,A=transported(Y)
    RR,_=sample_reciprocal(rng,n)
    # independent unbiased comparison residual-score mean; use many cheap prep draws.
    auxY=gamma(rng,128);wa=weights(auxY);ra,_=sample_reciprocal(rng,len(auxY));_,_,sa,_=transported(auxY)
    sb=np.mean(ra[:,None]*wa*sa,axis=0)
    xs=np.zeros((3,n,len(q)),complex);zs=xs.copy()
    xs[:2]=X.transpose(1,0,2);zs[:2]=H.transpose(1,0,2)
    # passive common Gaussian proposal mapped to its natural precision. Passive control
    # is only an unbiased zero in the stationary limit, not under this start.
    xs[2]=Y*np.sqrt(q/(1+K));zs[2]=-xs[2]/(2*(1+K))
    pol=np.zeros((6,3,n,7));stat=[]
    for j in range(round(.016/dt)):
        if j%round(.004/dt)==0:edge=np.moveaxis(centered(xs,zs),-2,0)
        Y1,J,m,hp,xp,it,ex,ez=imp.imp_step(xs,zs,realnoise(rng,n),dt,tol=dt**3)
        pol+=increment_control(xs,zs,Y1,J,m,hp,xp,dt,*edge)
        xs,zs=Y1,J;stat.append([it,ex,ez])
    v=merge(pol);vals=[];dvals=[];we=W.mean(1);wo=(W[:,0]-W[:,1])/2
    for p in range(3):
        f=v[p];df=v[p+3]
        fg=(f[0]+f[1])/2-f[2];dg=(df[0]+df[1])/2-df[2]
        fo=(f[0]-f[1])/2;do=(df[0]-df[1])/2
        # A sign-even control with passive subtraction; B sign-odd.
        raw=fg.copy();raw[:,4]=fo[:,4];rawd=dg.copy();rawd[:,4]=do[:,4]
        weighted=RR[:,None]*(we[:,None]*fg+wo[:,None]*fo)
        weighted[:,4]=RR*(we*fo[:,4]+wo*(f[0,:,4]+f[1,:,4])/2)
        weightedD=RR[:,None]*(we[:,None]*dg+wo[:,None]*do)
        weightedD[:,4]=RR*(we*do[:,4]+wo*(df[0,:,4]+df[1,:,4])/2)
        # exact ν3 ideal tilt initial score correction (active only). Passive control
        # tends to zero at physical stationarity by mixing; finite prep derivative differs.
        corr=RR[:,None]*(W[:,0,None]*(S[:,0]-sb[0])[:,None]*f[0]+W[:,1,None]*(S[:,1]-sb[1])[:,None]*f[1])/2
        corr[:,4]=RR*(W[:,0]*(S[:,0]-sb[0])*f[0,:,4]-W[:,1]*(S[:,1]-sb[1])*f[1,:,4])/2
        vals.append(np.stack([raw,weighted],axis=0));dvals.append(np.stack([rawd,weightedD,weightedD+corr],axis=0))
    V=np.array(vals);DV=np.array(dvals)
    np.savez_compressed(here/f'weighted_movie_{seed}.npz',value=V,derivative=DV,weights=W,reciprocal=RR)
    out=dict(scope='weighted ν3 comparison preparation, actual implicit original physical finite movie; no burn/actual stationary or KL certificate',seed=seed,n=n,dt=dt,value_mean=V.mean(2).tolist(),value_var=V.var(2,ddof=1).tolist(),derivative_mean=DV.mean(2).tolist(),derivative_var=DV.var(2,ddof=1).tolist(),score_mean_independent=sb.tolist(),solver_stats=np.max(stat,axis=0).tolist(),elapsed=time.time()-start)
    print(json.dumps(out),flush=True);return out
if __name__=='__main__':
    out=[]
    for seed in (202612270536,202612270537):
        out.append(run(seed,16));(here/'weighted_movie.json').write_text(json.dumps(out,indent=2)+'\n')
