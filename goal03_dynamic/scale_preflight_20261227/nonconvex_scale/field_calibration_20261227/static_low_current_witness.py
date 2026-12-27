"""Post-hoc static low-marginal current witnesses from existing approved unordered snapshots.
NOT a new experiment, not an arrow movie, not a registered acceptance test.
Fixed A/B closure and radial exchange geometry; calibration normalization from frozen R3.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,CAM,drift
from pathlib import Path
import numpy as np, hashlib,json
HERE=Path(__file__).resolve().parent
S=np.sqrt(np.array([.08324367493713677,.04741471918820516,.020772435198714915]))
CLOSURE={"A":np.array([1,2,1]),"B":np.array([-1,1,1])}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def measures(M,X,B,cam):
    ids=[M.idx[p] for p in CAM[cam]]
    z=X[:,ids]/S; b=B[:,ids]/S
    n=CLOSURE[cam]
    w=np.where(n[None,:]>0,z,z.conj()); bz=np.where(n[None,:]>0,b,b.conj())
    k=abs(n);v=w**k[None,:]
    vals=[];norms=[]
    for i in range(3):
        coef=k[i]*w[:,i]**(k[i]-1)*np.prod(v[:,np.arange(3)!=i],axis=1)
        vals.append(np.real(coef*bz[:,i]));norms.append(abs(coef)**2/2)
    vals.append(np.sum(vals,axis=0));norms.append(np.sum(norms,axis=0))
    rad=2*abs(z)**2;vrad=2*np.real(b*z.conj());D=1/(S*S)
    for i,j in [(0,1),(0,2),(1,2)]:
        vals.append((vrad[:,i]+2*D[i])*rad[:,j]-(vrad[:,j]+2*D[j])*rad[:,i])
        norms.append(rad[:,i]*rad[:,j]**2+rad[:,j]*rad[:,i]**2)
    # All witnesses use identity E v·W = E[b·W + D div W] at genuine stationarity.
    return np.stack([np.stack(vals,axis=-1),np.stack(norms,axis=-1)],axis=-1)
def analyze(R):
    r,h=PARAM[R];M=FieldStrang(R,r,h,H).model
    roots=[];rawshas=[]
    for seed in SEEDS[R]:
        src=HERE/f"R{R}_static_drift_{seed}_snapshots.npz"
        rec=json.loads((HERE/f"R{R}_static_drift_{seed}_receipt.json").read_text())
        assert sha(src)==rec["sha256"]
        rawshas.append(rec["sha256"]);arr=np.load(src)["snapshots"];levs=[]
        for level in range(2):
            chains=[]
            for c in range(N):
                X=arr[level,:,c,:];B=np.concatenate([drift(M,X[i:i+8]) for i in range(0,len(X),8)])
                chains.append([measures(M,X,B,cam).mean(0) for cam in CAM])
            levs.append(chains)
        roots.append(levs)
    x=np.concatenate(roots,axis=1)
    def get(x):
        m=x.mean(1)
        return np.concatenate([m,m[...,0:1]/np.sqrt(m[...,1:2])],axis=-1)
    y=get(x);jk=np.array([get(np.delete(x,c,axis=1)) for c in range(x.shape[1])]);se=np.sqrt((len(jk)-1)/len(jk)*((jk-jk.mean(0))**2).sum(0))
    out=dict(scope="Post-hoc exploratory true static Stein current witness plug-in; no new acquisitions or certified lower",R=R,raw_sha256=rawshas,normalization_s=S.tolist(),axes=["level","A/B","witness","current numerator, vector L2 norm2, signed normalized numerator"],witnesses=["phase_mode_1","phase_mode_2","phase_mode_3","phase_sum_gradient_zero","radial_12","radial_13","radial_23"],point=y.tolist(),chain_jackknife_SE=se.tolist())
    (HERE/f"R{R}_static_low_current_witness.json").write_text(json.dumps(out,indent=2)+"\n")
    print(R,"current/SE fine",np.round(y[1,:,:,2],4).tolist(),np.round(se[1,:,:,2],4).tolist(),flush=True)
if __name__=="__main__":
    for R in PARAM:analyze(R)

