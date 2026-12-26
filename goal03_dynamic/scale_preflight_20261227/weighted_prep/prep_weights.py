"""Exact-normalizer-free comparison preparation weighting and coupled independence-MH diagnostics."""
import os,sys,time,json
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'centered_movie_pair'))
from paired_movie import initial,realnoise,q,N,obs,b,fields
# source relative Gaussian sign likelihood w (unnormalized) and exact Z bounds
c=1.2;r=.5
def weights(Y):return np.exp(initial(Y)).T
def gamma(rng,n):return realnoise(rng,n)/np.sqrt(q)
def sample_reciprocal(rng,n):
    # Randomly stopped sum with survival r^j. Independent normalizer, same Z for signs.
    rem=rng.geometric(1-r,size=n)-1
    acc=np.ones(n);prod=np.ones(n)
    for j in range(1,int(rem.max())+1):
        ix=np.flatnonzero(rem>=j)
        prod[ix]*=(1-weights(gamma(rng,len(ix)))[:,0]/c)/r
        acc[ix]+=prod[ix]
    return acc/c,rem

def moments(Y):
    X=Y.copy();X[:,61]+=b
    return np.column_stack([X[:,61].real,np.sum(abs(X)**2,axis=1),abs(X[:,obs[3]])**2,abs(X[:,obs[4]])**2,abs(X[:,obs[5]])**2])
def indep_step(X,w,rng):
    Z=gamma(rng,len(X));v=weights(Z)[:,0];u=rng.random(len(X))
    ac=u<np.minimum(1,v/w);out=np.where(ac[:,None],Z,X)
    return out,np.where(ac,v,w),ac
def coupled(seed,n=512):
    rng=np.random.default_rng(seed);X=gamma(rng,n);Y=gamma(rng,n);wx=weights(X)[:,0];wy=weights(Y)[:,0]
    # lag-one coupling: X1 against Y0; if not met, advance with common proposal.
    X1,wx,ac=indep_step(X,wx,rng);lag=np.zeros(n,int);H=moments(X).copy()
    X=X1;maxiter=100
    for j in range(1,maxiter+1):
        ix=np.flatnonzero(lag==0)
        if not len(ix):break
        eq=np.all(X[ix]==Y[ix],axis=1);lag[ix[eq]]=j
        ix=ix[~eq]
        if not len(ix):continue
        H[ix]+=moments(X[ix])-moments(Y[ix])
        Z=gamma(rng,len(ix));wz=weights(Z)[:,0];u=rng.random(len(ix))
        ax=u<np.minimum(1,wz/wx[ix]);ay=u<np.minimum(1,wz/wy[ix])
        X[ix[ax]]=Z[ax];wx[ix[ax]]=wz[ax]
        Y[ix[ay]]=Z[ay];wy[ix[ay]]=wz[ay]
    assert np.all(lag>0),'pilot meeting not complete; do not censor'
    return H,lag

def run(seed,n=4096):
    rng=np.random.default_rng(seed);start=time.time();Ws=[];Fs=[];Rs=[];Ns=[]
    for k in range(0,n,128):
        Y=gamma(rng,min(128,n-k));w=weights(Y);m=moments(Y);R,Nr=sample_reciprocal(rng,len(Y))
        Ws.append(w);Fs.append(m);Rs.append(R);Ns.append(Nr)
    W=np.concatenate(Ws);F=np.concatenate(Fs);R=np.concatenate(Rs);Nr=np.concatenate(Ns)
    # unbiased normalization-free centered moments with arbitrary fixed reference expectations
    ref=np.array([b,b*b+np.sum(1/q),1/q[obs[3]],1/q[obs[4]],1/q[obs[5]]])
    raw=R[:,None]*W[:,0,None]*F
    cv=ref[None]+R[:,None]*W[:,0,None]*(F-ref[None])
    H,lag=coupled(seed+1,512)
    out=dict(scope='ν3 analytic comparison, NOT physical stationary μ; unbiased weighted normalizer and lag-one MH comparison estimators, ordinary pseudo-random development',seed=seed,n=n,weight_mean=W.mean(0).tolist(),weight_second=(W**2).mean(0).tolist(),weight_max=W.max(0).tolist(),sign_weight_correlation=float(np.corrcoef(W.T)[0,1]),reciprocal_mean=float(R.mean()),reciprocal_SE=float(R.std(ddof=1)/np.sqrt(n)),reciprocal_second=float(np.mean(R**2)),mean_random_terms=float(Nr.mean()),max_random_terms=int(Nr.max()),centered_moments=cv.mean(0).tolist(),centered_SE=(cv.std(0,ddof=1)/np.sqrt(n)).tolist(),raw_moments=raw.mean(0).tolist(),raw_SE=(raw.std(0,ddof=1)/np.sqrt(n)).tolist(),coupled_MH_moments=H.mean(0).tolist(),coupled_MH_SE=(H.std(0,ddof=1)/np.sqrt(len(H))).tolist(),meeting_mean=float(lag.mean()),meeting_quantiles=np.quantile(lag,[.5,.9,.99,1]).tolist(),elapsed=time.time()-start)
    np.savez_compressed(here/f'prep_{seed}.npz',weights=W,moments=F,reciprocal=R,terms=Nr,unbiased_centered=cv,mh=H,meeting=lag)
    print(json.dumps(out),flush=True);return out
if __name__=='__main__':
    out=[]
    for seed in (202612270530,202612270532):
        out.append(run(seed,2048));(here/'prep_weights.json').write_text(json.dumps(out,indent=2)+'\n')
