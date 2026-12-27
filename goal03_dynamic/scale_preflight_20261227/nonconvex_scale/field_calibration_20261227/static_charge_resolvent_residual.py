"""True generator equation residual diagnostic in fixed charge p=(1,0,0).
All actual static snapshots already acquired; no new paths. Exact dual inequality
is population level; empirical moments do not establish certified intervals.
"""
from static_active_hodge_projection import features
from static_active_harmonic_graph import LAMS,invsqrt
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,drift
from pathlib import Path
from scipy.fft import fftn
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def batch(M,X):
 b=drift(M,X);Y=M.field(X);cube=M.modes(Y**3);sqfull=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
 gram=np.einsum('sn,ni,nj->sij',abs(X)**2,M.keys,M.keys)
 q=np.array([1.,0.,0.]);pen=np.linalg.inv(gram)[:,0,0]
 out=[]
 for cam in ['A','B']:
  f,c=features(M,X,cam,Y,sqfull,cube);lf=np.einsum('bin,bn->bi',c,b);lf[:,-1]+=6*M.N*X[:,M.idx[(1,0,0)]]
  out.append(np.stack([f,lf],axis=1))
 return np.stack(out,1),pen
def fit_resid(B,F,w):
 B=B*np.sqrt(w)[:,None];F=F*np.sqrt(w)[:,None]
 scale=np.sqrt(np.mean(abs(B)**2,axis=0));keep=scale>1e-12
 B=B[:,keep]/scale[keep];A=np.vstack([B.real,B.imag]);Y=np.vstack([F.real,F.imag])
 coef=np.zeros((len(scale),F.shape[1]));coef[keep]=np.linalg.lstsq(A,Y,rcond=1e-8)[0]/scale[keep,None]
 return coef
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;roots=[];shas=[]
 for seed in SEEDS[R]:
  p=HERE/f"R{R}_static_drift_{seed}_snapshots.npz";rec=json.loads((HERE/f"R{R}_static_drift_{seed}_receipt.json").read_text());assert sha(p)==rec["sha256"];shas.append(rec["sha256"]);a=np.load(p)["snapshots"];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    chunks=[batch(M,a[l,j:j+8,c,:])for j in range(0,a.shape[1],8)]
    chains.append([np.concatenate([x[k]for x in chunks])for k in range(2)])
   levels.append(chains)
  roots.append(levels)
 def calc(skip=None):
  res=[]
  for lev in range(2):
   data=[[v for c,v in enumerate(roots[r][lev])if (r,c)!=skip]for r in range(2)]
   vals=[]
   for rr in range(2):
    train=[np.concatenate([v[k]for v in data[1-rr]])for k in range(2)];test=[np.concatenate([v[k]for v in data[rr]])for k in range(2)]
    cs=[]
    for cam in range(2):
     f,lf=train[0][:,cam,0],train[0][:,cam,1];g,lg=test[0][:,cam,0],test[0][:,cam,1]
     ww=invsqrt((f[:,:2].conj().T@f[:,:2]).real/len(f));F=f[:,:2]@ww;G=g[:,:2]@ww;results=[]
     for lam in LAMS:
      # approximate lambda R_lambda f via charge-weighted least squares
      w=1/(lam+train[1]);v=1/(lam+test[1]);coef=fit_resid(lam*f-lf,lam*F,w)
      U=g@coef;residual=lam*G-(lam*g-lg)@coef
      mat=(G.conj().T@U).real/len(G);pr=mat[0,1]-mat[1,0]
      dualG=np.sqrt(np.mean(abs(G)**2*v[:,None],axis=0))
      dualr=np.sqrt(np.mean(abs(residual)**2*v[:,None],axis=0))
      dualerr=dualG[0]*dualr[1]+dualG[1]*dualr[0]
      crude=np.sqrt(np.mean(abs(G)**2,axis=0));cr=np.sqrt(np.mean(abs(residual)**2,axis=0))
      crudeerr=(crude[0]*cr[1]+crude[1]*cr[0])/lam
      results.append([pr,dualerr,crudeerr,*dualr,*dualG,float(np.mean(test[1]))])
     cs.append(results)
    vals.append(cs)
   res.append(vals)
  return np.array(res)
 point=calc();jk=np.array([calc((r,c))for r in range(2)for c in range(N)])
 # root-specific coefficients; averaging diagnostics only, not a confidence interval.
 avg=point.mean(1);j=jk.mean(2);se=np.sqrt((len(j)-1)/len(j)*((j-j.mean(0))**2).sum(0))
 out=dict(scope='actual generator residual dual norm population certificate formula, plug-in static moments ONLY, not certified; no new paths',R=R,raw_sha256=shas,charge=[1,0,0],lambdas_engineering=LAMS,axes=['level','held_root','camera','lambda','columns'],columns=['approx_lambda_skew','weighted_dual_error_envelope_plugin','crude_L2_error_envelope_plugin','dual_residual_1','dual_residual_2','dual_target_1','dual_target_2','mean_charge_penalty'],root_points=point.tolist(),root_mean=avg.tolist(),chain_refit_jackknife_SE=se.tolist())
 (HERE/f'R{R}_static_charge_resolvent_residual.json').write_text(json.dumps(out,indent=2)+'\n')
 print(R,'fine lambda10',avg[1,:,2].tolist(),'SE',se[1,:,2].tolist(),flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
