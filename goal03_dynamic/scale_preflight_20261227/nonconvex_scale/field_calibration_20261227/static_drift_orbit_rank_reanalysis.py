"""Exploratory rank/radial reanalysis of existing approved unordered static snapshots.
No unregularized inverse tail estimate; no new acquisition or pass criterion.
"""
import json,hashlib,numpy as np
from pathlib import Path
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,CAM,drift
HERE=Path(__file__).resolve().parent
ETA=np.array([.001,.01,.1,1.,10.])
C=(7-np.sqrt(45))/2
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def analyze(R):
    r,H0=PARAM[R];M=FieldStrang(R,r,H0,H).model;kap=R/3
    rows=[];min_margin=1e100
    for seed in SEEDS[R]:
        src=HERE/f"R{R}_static_drift_{seed}_snapshots.npz"
        rec=json.loads((HERE/f"R{R}_static_drift_{seed}_receipt.json").read_text())
        assert rec["sha256"]==sha(src)
        arr=np.load(src)["snapshots"];levs=[]
        for level in range(2):
            chains=[]
            for c in range(N):
                X=arr[level,:,c,:];B=np.concatenate([drift(M,X[j:j+8]) for j in range(0,len(X),8)])
                camdata=[]
                for name,ps in CAM.items():
                    q=np.array([p[:2] for p in ps],float)
                    sig=np.array([NOISE[int(9*np.dot(p,p))] for p in ps])
                    ids=[M.idx[p] for p in ps];Z=X[:,ids];V=B[:,ids]
                    radii=2*abs(Z)**2/sig
                    gram=sum(rad[:,None,None]*np.outer(p,p)[None,:,:] for rad,p in zip(radii.T,q))
                    lam=np.linalg.eigvalsh(gram)[:,0];second=np.sort(radii,axis=1)[:,1]
                    min_margin=min(min_margin,float(np.min(lam-C*second)))
                    pairs=[]
                    for i,j in [(0,1),(0,2),(1,2)]:
                        # physical real radius squared and b dot x/D
                        rad2=2*np.sum(abs(Z[:,[i,j]])**2,axis=1)/kap
                        bx_over_D=2*np.real(np.sum(V[:,[i,j]]*Z[:,[i,j]].conj(),axis=1))
                        smax=max(sig[i],sig[j])/kap
                        a=(2*ETA/C)*smax
                        den=rad2[:,None]+a[None,:]
                        rhs=-np.mean(bx_over_D[:,None]/den,axis=0)
                        lhs=np.mean(2/den+2*a[None,:]/den**2,axis=0)
                        pairs.append(np.stack([np.mean((2*ETA/C)/(radii[:,i,None]+radii[:,j,None]+2*ETA/C),axis=0),
                                               smax*rhs/2, smax*lhs/2],axis=0))
                    camdata.append(np.stack([np.mean(ETA/(lam[:,None]+ETA),axis=0),
                        np.sum(np.asarray(pairs)[:,0,:],axis=0),np.sum(np.asarray(pairs)[:,1,:],axis=0),
                        np.sum(np.asarray(pairs)[:,2,:],axis=0)]))
                chains.append(camdata)
            levs.append(chains)
        rows.append(levs)
    x=np.concatenate(rows,axis=1);point=x.mean(1)
    jk=np.array([np.delete(x,i,axis=1).mean(1) for i in range(x.shape[1])])
    se=np.sqrt((len(jk)-1)/len(jk)*((jk-jk.mean(0))**2).sum(0))
    out=dict(scope="exploratory regularized static-only, no new physics, no continuum certificate",R=R,eta=ETA.tolist(),c=float(C),min_pointwise_gram_margin=min_margin,
        axes=["coarse/fine","camera A/B","ridge mean, paired bound sum, static radial RHS dimensionless sum, static radial LHS dimensionless sum","eta"],
        point=point.tolist(),chain_jackknife_SE=se.tolist())
    (HERE/f"R{R}_static_orbit_rank_reanalysis.json").write_text(json.dumps(out,indent=2)+"\n")
    print(R,"min margin",min_margin,"fine eta1 ridge/pair bound",point[1,:,0,3].tolist(),point[1,:,1,3].tolist(),flush=True)
if __name__=="__main__":
    for R in PARAM:analyze(R)

