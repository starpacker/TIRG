"""OU Poisson control for exact steady generator antisymmetry; old unordered snapshots.
No new dynamics, acquisitions, or confirmation. Plug-in finite-step diagnostics.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,CAM,drift
from static_low_current_witness import S,CLOSURE
from pathlib import Path
from itertools import combinations
import numpy as np,json,hashlib
HERE=Path(__file__).parent
PAIRS=list(combinations(range(4),2))
D=1/(2*S*S)
def evaluate(M,X,B,cam):
    ids=[M.idx[p]for p in CAM[cam]]
    z=X[:,ids]/S;b=B[:,ids]/S
    rates=M.K[ids]+M.m[0];db=b+z*rates
    n=CLOSURE[cam];k=abs(n);w=np.where(n>0,z,z.conj());bw=np.where(n>0,b,b.conj());dw=np.where(n>0,db,db.conj())
    v=w**k[None,:];g=np.prod(v,axis=1).real
    grad=np.stack([k[i]*w[:,i]**(k[i]-1)*np.prod(v[:,np.arange(3)!=i],axis=1) for i in range(3)],axis=1)
    l_g=np.real(np.sum(grad*bw,axis=-1));dl_g=np.real(np.sum(grad*dw,axis=-1))
    f=abs(z)**2;lf=2*np.real(z.conj()*b)+4*D;dlf=2*np.real(z.conj()*db)
    en=np.c_[4*D*f,np.sum(D*abs(grad)**2,axis=1)]
    F=np.c_[f,g];L=np.c_[lf,l_g]
    omega=np.dot(k,rates)
    out=[]
    for i,j in PAIRS:
        raw=F[:,i]*L[:,j]-L[:,i]*F[:,j]
        if j==3:
            a=(omega-2*rates[i])/(omega+2*rates[i])
            bet=4*D[i]*(1+a*(1+k[i]))/omega
            cv=a*(f[:,i]*l_g+lf[:,i]*g+4*D[i]*k[i]*g)+bet*l_g
            direct=((1-a)*f[:,i]-bet)*dl_g-(1+a)*g*dlf[:,i]
        else:
            a=(rates[j]-rates[i])/(rates[i]+rates[j])
            bet=2*D[j]*(a-1)/rates[i]
            gam=2*D[i]*(a+1)/rates[j]
            cv=a*(f[:,i]*lf[:,j]+lf[:,i]*f[:,j])+bet*lf[:,i]+gam*lf[:,j]
            direct=((1-a)*f[:,i]-gam)*dlf[:,j]-((1+a)*f[:,j]+bet)*dlf[:,i]
        assert np.allclose(raw-cv,direct,atol=1e-8,rtol=1e-9)
        out.append(np.stack([raw,direct,cv,en[:,i],en[:,j]],axis=1))
    return np.stack(out,axis=1)
def analyze(R):
    r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;roots=[];pins=[]
    for seed in SEEDS[R]:
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256']
        pins.append(rec['sha256']);snapshot=np.load(p)['snapshots'];lev=[]
        for l in range(2):
            chain=[]
            for c in range(N):
                X=snapshot[l,:,c,:];B=np.concatenate([drift(M,X[j:j+12]) for j in range(0,len(X),12)])
                chain.append([evaluate(M,X,B,cam)for cam in CAM])
            lev.append(chain)
        roots.append(lev)
    # (root, level, chain, camera, sample, pair, stat)
    Q=np.array(roots)
    def summarize(a):
        # a=(chain,camera,sample,pair,stat) each sample contributes to chain averages.
        x=a.mean(2);m=x.mean(0);norm=np.sqrt(m[...,3]*m[...,4])
        out=m[...,:3]/norm[...,None]
        jk=[]
        for i in range(len(x)):
            z=np.delete(x,i,axis=0).mean(0);jk.append(z[...,:3]/np.sqrt(z[...,3]*z[...,4])[...,None])
        jk=np.array(jk);se=np.sqrt((len(jk)-1)/len(jk)*np.sum((jk-jk.mean(0))**2,0))
        # Independent root-level means remain explicit.
        vv=np.var(a[...,:2],axis=2,ddof=1).mean(0) # per-chain instantaneous variance averaged only
        return dict(point=out.tolist(),chain_jackknife_SE=se.tolist(),variance_ratio_raw_over_controlled=(vv[...,0]/vv[...,1]).tolist())
    out={}
    for lev in range(2):
        both=Q[:,lev].reshape(2*N,*Q.shape[3:])
        out[str(lev)]=dict(all=summarize(both),roots=[summarize(Q[i,lev]) for i in range(2)])
    f=out['1']['all']
    point=np.array(f['point']);se=np.array(f['chain_jackknife_SE']);v=np.array(f['variance_ratio_raw_over_controlled'])
    print(R,'A/B fine radial closure raw,ctrl and SE',np.round(point[:,[2,4,5],:2],4).tolist(),np.round(se[:,[2,4,5],:2],4).tolist(),'instant variance ratios',np.round(v,2).tolist(),flush=True)
    (HERE/f'R{R}_static_neutral_skew_poisson_control.json').write_text(json.dumps(dict(R=R,scope='old approved unordered static finite-step samples; exact stationarity control algebra, nominal moments not certified; no new acquisition',raw_sha256=pins,rates=[float(M.K[M.idx[p]]+M.m[0])for p in list(CAM.values())[0]],D=D.tolist(),pair_indices=PAIRS,camera=list(CAM),features=['r1','r2','r3','closure'],columns=['raw','controlled','Lpsi'],levels=out),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:analyze(R)
