"""Exact stationary generator controls for all skew entries on the finite graph.
Same archived static snapshots, no path purchases. Crossfit by independent root.
"""
from static_active_hodge_projection import make_grad,features
from static_hodge_energy_control_variate import lap,prepare
from static_phase_skew_control_variate import fit
from static_active_harmonic_graph import analyze_matrix,LAMS
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,drift
from pathlib import Path
from scipy.fft import fftn
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def batch(M,X,pre):
 b=drift(M,X);Y=M.field(X);sq=M.modes(Y*Y);cube=M.modes(Y**3);sqfull=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
 G,_=make_grad(M,X,Y,sq,cube)
 LF=np.einsum('ban,bn->ba',G.conj(),b).real+lap(M,X,pre)
 mats=[];controls=[]
 for cam in ['A','B']:
  f,c=features(M,X,cam,Y,sqfull,cube);lf=np.einsum('bin,bn->bi',c,b)
  lf[:,-1]+=6*M.N*X[:,M.idx[(1,0,0)]]
  C=np.einsum('bi,bj->bij',f.conj(),f).real
  E=np.einsum('bin,bjn->bij',c.conj(),c).real
  L=np.einsum('bi,bj->bij',f.conj(),lf).real
  # product rule: generator of Re(conj(f_i)*f_j); true stationary mean 0
  product=L+L.transpose(0,2,1)+2*E
  tri=np.triu_indices(f.shape[1])
  controls.append(np.concatenate([LF,product[:,tri[0],tri[1]]],axis=1))
  mats.append(np.stack([C,E,L],axis=1))
 return np.stack(mats,1),np.stack(controls,1)
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pre=prepare(M);roots=[];shas=[]
 for seed in SEEDS[R]:
  p=HERE/f"R{R}_static_drift_{seed}_snapshots.npz";rec=json.loads((HERE/f"R{R}_static_drift_{seed}_receipt.json").read_text());assert sha(p)==rec["sha256"];shas.append(rec["sha256"]);a=np.load(p)["snapshots"];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    chunks=[batch(M,a[l,j:j+8,c,:],pre) for j in range(0,a.shape[1],8)]
    chains.append([np.concatenate([x[k] for x in chunks]) for k in range(2)])
   levels.append(chains)
  roots.append(levels)
 def calc(skip=None):
  out=[];forms=[];rank=[]
  for lev in range(2):
   data=[[v for c,v in enumerate(roots[r][lev]) if (r,c)!=skip]for r in range(2)]
   vals=[];rr=[]
   for r in range(2):
    train=[np.concatenate([v[k] for v in data[1-r]])for k in range(2)]
    test=[np.concatenate([v[k] for v in data[r]])for k in range(2)]
    fms=[]
    for c in range(2):
     mt=train[0][:,c];me=test[0][:,c]
     L=mt[:,2];Z=(L-L.transpose(0,2,1))/2;L=me[:,2];T=(L-L.transpose(0,2,1))/2
     tri=np.triu_indices(L.shape[1],1)
     coef=fit(train[1][:,c],Z[:,tri[0],tri[1]])
     cv=(T[:,tri[0],tri[1]]-test[1][:,c]@coef).mean(0)
     A=np.zeros_like(L[0]);A[tri]=cv;A-=A.T
     C,E,Lm=me.mean(0);fms.append(np.stack([np.stack([C,E,Lm]),np.stack([C,E,-E+A])]))
     rr.append(np.max(abs((A+A.T))))
    vals.append(fms)
   fm=np.mean(vals,0);forms.append(fm);rank.append(rr)
   out.append([[[analyze_matrix(*fm[c,v],la)for la in LAMS]for c in range(2)]for v in range(2)])
  return np.array(out),np.array(forms),np.array(rank)
 point,forms,anti=calc();jk=np.array([calc((r,c))[0]for r in range(2)for c in range(N)])
 se=np.sqrt((len(jk)-1)/len(jk)*((jk-jk.mean(0))**2).sum(0))
 res=dict(scope="same static archive, actual generator skew with exact stationary zero-mean controls. Finite-burn/step and finite-basis limits; not rigorous upper bound for full resolvent nor KL",R=R,raw_sha256=shas,controls="prior invariant LF plus all Re(conj(f_i)*f_j) generator product rules, cross-fit independent roots; cutoff 1e-6; no posterior tuning",axes=['level','raw/controlled','A/B','lambda','columns'],lambdas_engineering=list(LAMS),columns=['Qrank','B_centered_norm','active_C_norm','U_01','feedback_01','F_eff_01','lambda_projected_resolvent_skew_01','raw_stationarity_defect_or_CV_tautological','Schur_error','A_norm','H_norm','whitening_error'],point=point.tolist(),chain_crossfit_jackknife_SE=se.tolist(),forms= forms.tolist(),antisymmetry_error=anti.tolist())
 (HERE/f"R{R}_static_harmonic_skew_control_variate.json").write_text(json.dumps(res,indent=2)+"\n")
 print(R,"fine lambda10",point[1,:,:,2,2:7].tolist(),"SE",se[1,:,:,2,2:7].tolist(),flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
