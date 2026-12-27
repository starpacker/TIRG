"""Secondary static reanalysis of frozen full-state snapshots only.
No trajectories, no changes to primary acceptance, no R6.
Moment grid m=1,2,3,4 predeclared in fae1624. Optional orbital
small-ball descriptive grid is exploratory and cannot certify a power.
"""
import json,hashlib
import numpy as np
from pathlib import Path
from static_drift_moment_diagnostic import (FieldStrang,PARAM,SEEDS,H,N,
    SAMPLE,STRIDE,NOISE,CAM,measures,posreps)
HERE=Path(__file__).resolve().parent
P=(2,4,6,8)
ETA=(.001,.01,.1,1.,10.)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def analyze(R):
    r,H0=PARAM[R];M=FieldStrang(R,r,H0,H).model;kap=R/3
    allm=[];orb=[];shas=[]
    # store chain means of nonnegative powers to avoid treating repeated
    # snapshots as independent; groups and all powers are reported.
    for seed in SEEDS[R]:
        src=HERE/f"R{R}_static_drift_{seed}_snapshots.npz"
        receipt=json.loads((HERE/f"R{R}_static_drift_{seed}_receipt.json").read_text())
        assert receipt["sha256"]==sha(src)
        a=np.load(src)["snapshots"]
        assert a.shape==(2,round(SAMPLE/STRIDE),N,M.N)
        levs=[];ol=[]
        for level in range(2):
            chains=[];oc=[]
            for c in range(N):
                chunks=[]
                X=a[level,:,c,:]
                for j in range(0,len(X),8):
                    v,lab,_=measures(M,X[j:j+8])
                    vals=np.stack([v[...,0]/kap**2,v[...,1]/kap**4],axis=-1)
                    chunks.append(np.stack([vals**(p//2) for p in P],axis=-1))
                chains.append(np.concatenate(chunks,axis=0).mean(0))
                cams=[]
                for name,ps in CAM.items():
                    rad=[];q=[]
                    for p in ps:
                        k=9*np.dot(p,p)
                        rad.append(2*abs(X[:,M.idx[p]])**2/NOISE[k])
                        q.append(np.asarray(p[:2],float))
                    gram=sum(s[:,None,None]*np.outer(p,p)[None,:,:] for s,p in zip(rad,q))
                    lam=np.linalg.eigvalsh(gram)[:,0]
                    cams.append([np.mean(lam<e) for e in ETA]+[lam.mean(),lam.min()])
                oc.append(cams)
            levs.append(chains);ol.append(oc)
        allm.append(np.array(levs));orb.append(np.array(ol));shas.append(receipt["sha256"])
    data=np.concatenate(allm,axis=1);o=np.concatenate(orb,axis=1)
    groups={f"{p}_{part}":[i] for i,(p,part,K) in enumerate(lab)}
    for K in NOISE:groups[f"shell_{K}"]=[i for i,(_,_,k) in enumerate(lab) if k==K]
    for name,ps in CAM.items():
        for i,p in enumerate(ps):
            q=p if p in posreps(M) else tuple(-v for v in p)
            groups[f"camera_{name}_{i}"]=[j for j,(s,part,K) in enumerate(lab) if s==q]
    def values(data,idx):
        mom=data[:,:,idx,:,:].mean((1,2))
        return np.stack([mom,mom**(1/np.asarray(P)[None,None,:])],axis=1)
    def summaries(raw,jack):
        se=np.sqrt((len(jack)-1)/len(jack)*((jack-jack.mean(0))**2).sum(0))
        d=jack[:,1]-jack[:,0]
        dse=np.sqrt((len(jack)-1)/len(jack)*((d-d.mean(0))**2).sum(0))
        return dict(coarse_fine=raw.tolist(),chain_jackknife_SE=se.tolist(),
                    paired_delta=(raw[1]-raw[0]).tolist(),paired_delta_SE=dse.tolist())
    result={}
    for g,idx in groups.items():
        raw=values(data,idx)
        jack=np.array([values(np.delete(data,c,axis=1),idx) for c in range(data.shape[1])])
        result[g]=summaries(raw,jack)
    raw=o.mean(1)
    jack=np.array([np.delete(o,c,axis=1).mean(1) for c in range(o.shape[1])])
    payload=dict(scope="same frozen static unordered snaps secondary finite-step diagnostic, no new acquisitions; no Gate D",
       R=R,raw_sha256=shas,powers=list(P),value_axes=["coarse/fine","raw moment / p-root","b_phys/sqrtD or Jacobian phys norm","p"],
       groups=result,orbital_exploratory=dict(cameras=list(CAM),eta=list(ETA),columns=[f"fraction_lambda_lt_{e}" for e in ETA]+["mean_lambda","mean_chain_min_lambda"],summary=summaries(raw,jack)))
    (HERE/f"R{R}_static_drift_higher_moments.json").write_text(json.dumps(payload,indent=2)+"\n")
    for g in [k for k in result if k.startswith("shell_")]:
        print(R,g,"fine p-roots",np.array(result[g]["coarse_fine"])[1,1].tolist(),flush=True)
    print(R,"orbital fine",raw[1].tolist(),flush=True)
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("--R",type=int,choices=PARAM,required=True);a=p.parse_args();analyze(a.R)

