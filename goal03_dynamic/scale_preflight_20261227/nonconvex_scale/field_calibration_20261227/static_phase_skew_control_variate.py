"""Exact stationary zero-mean controls for low phase skew witness.
Same approved static unordered snapshots; no extra dynamics; estimated finite-step only.
"""
from static_active_hodge_projection import make_grad,features
from static_hodge_energy_control_variate import lap,prepare
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,drift
from pathlib import Path
from scipy.fft import fftn
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def calc(M,X,pre):
 b=drift(M,X);Y=M.field(X);sq=M.modes(Y*Y);cube=M.modes(Y**3);sqfull=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
 G,labs=make_grad(M,X,Y,sq,cube)
 LF=np.einsum('ban,bn->ba',G.conj(),b).real+lap(M,X,pre)
 zs=[];gps=[]
 for cam in ["A","B"]:
  f,c=features(M,X,cam,Y,sqfull,cube);f=f[:,:2];c=c[:,:2];lf=np.einsum('bin,bn->bi',c,b)
  z=.5*np.real(f[:,0].conj()*lf[:,1]-f[:,1].conj()*lf[:,0])
  gp=10*np.einsum('bi,bj->bij',f.conj(),f).real+np.einsum('bin,bjn->bij',c.conj(),c).real
  zs.append(z);gps.append(gp)
 return LF,np.stack(zs,1),np.stack(gps,1)
def fit(X,Z):
 Xc=X-X.mean(0);Zc=Z-Z.mean(0);s=np.sqrt(np.mean(Xc*Xc,0));keep=s>1e-10
 Y=Xc[:,keep]/s[keep];G=Y.T@Y/len(Y);C=Y.T@Zc/len(Y)
 ev,V=np.linalg.eigh((G+G.T)/2);good=ev>ev.max()*1e-6
 coef=np.zeros((X.shape[1],Z.shape[1]));coef[keep]=((V[:,good]/ev[good])@(V[:,good].T@C))/s[keep,None]
 return coef
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pre=prepare(M);roots=[]
 for seed in SEEDS[R]:
  p=HERE/f"R{R}_static_drift_{seed}_snapshots.npz";rec=json.loads((HERE/f"R{R}_static_drift_{seed}_receipt.json").read_text());assert sha(p)==rec["sha256"];a=np.load(p)["snapshots"];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    chunks=[calc(M,a[l,j:j+8,c,:],pre) for j in range(0,a.shape[1],8)]
    chains.append([np.concatenate([x[k] for x in chunks]) for k in range(3)])
   levels.append(chains)
  roots.append(levels)
 def estimates(skip=None):
  out=[]
  for lev in range(2):
   data=[[v for c,v in enumerate(roots[r][lev]) if (r,c)!=skip]for r in range(2)]
   vals=[];gg=[]
   for r in range(2):
    train=[np.concatenate([v[k] for v in data[1-r]])for k in range(3)]
    test=[np.concatenate([v[k] for v in data[r]])for k in range(3)]
    coef=fit(train[0],train[1]);vals.append(np.stack([test[1].mean(0),(test[1]-test[0]@coef).mean(0)]));gg.append(test[2].mean(0))
   v=np.mean(vals,axis=0);den=np.sqrt(np.linalg.det(np.mean(gg,axis=0)))
   out.append(v/den[None])
  return np.array(out)
 point=estimates();jk=np.array([estimates((r,c)) for r in range(2)for c in range(N)])
 se=np.sqrt((len(jk)-1)/len(jk)*((jk-jk.mean(0))**2).sum(0))
 out=dict(scope="direct P low phase-pair skew, exact stationary zero-mean control variate crossfit; not full lifted graph, finite-step/burn no certificate",R=R,lambda_engineering=10.,axes=["level","raw/controlled","A/B"],point=point.tolist(),chain_crossfit_jackknife_SE=se.tolist())
 (HERE/f"R{R}_static_phase_skew_control_variate.json").write_text(json.dumps(out,indent=2)+"\n")
 print(R,"fine raw, CV",point[1].tolist(),"SE",se[1].tolist(),flush=True)
if __name__=="__main__":
 for R in PARAM:run(R)

