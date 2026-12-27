"""No-current-error certificate: stationary adjoint residual square completion.
No new physical calls. Actual snapshots, two independent roots; finite sample plug-ins only.
"""
from static_active_hodge_projection import features
from static_active_harmonic_graph import LAMS,invsqrt
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,drift
from static_charge_resolvent_residual import fit_resid
from charge_joint_dual import local_cost
from pathlib import Path
from scipy.fft import fftn
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
P=np.array([1.,0.,0.])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def batch(M,X):
 b=drift(M,X);Y=M.field(X);cube=M.modes(Y**3);sqfull=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
 Gamma=np.einsum('sn,ni,nj->sij',abs(X)**2,M.keys,M.keys)
 assert np.linalg.eigvalsh(Gamma).min()>0
 cams=[];der=[]
 for cam in ['A','B']:
  f,c=features(M,X,cam,Y,sqfull,cube);lf=np.einsum('sjn,sn->sj',c,b);lf[:,-1]+=6*M.N*X[:,M.idx[(1,0,0)]]
  E=np.einsum('sin,sjn->sij',c.conj(),c).real
  cams.append(np.stack([f,lf],axis=1));der.append(E)
 return dict(cams=np.stack(cams,1),E=np.stack(der,1),Gamma=Gamma)
def concat(data):return {k:np.concatenate([v[k]for v in data]) for k in data[0]}
def fit_sq(f,B,F,w):
 H=(B.conj().T@(B*w[:,None])).real/len(B)
 rhs=((B.conj().T@(F*w[:,None]))-2*f.conj().T@F).real/len(B)
 scale=np.sqrt(np.maximum(np.diag(H),1e-30));G=H/scale[:,None]/scale[None,:];ev,V=np.linalg.eigh((G+G.T)/2);keep=ev>ev.max()*1e-8
 return -(V[:,keep]/ev[keep])@(V[:,keep].T@(rhs/scale[:,None]))/scale[:,None]
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;roots=[];shas=[]
 for seed in SEEDS[R]:
  p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rec['sha256'];shas.append(rec['sha256']);a=np.load(p)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    chunks=[batch(M,a[l,j:j+8,c,:])for j in range(0,a.shape[1],8)]
    chains.append(concat(chunks))
   levels.append(chains)
  roots.append(levels)
 def calc(skip=None):
  out=[]
  for lev in range(2):
   data=[[v for c,v in enumerate(roots[r][lev])if (r,c)!=skip]for r in range(2)]
   vals=[]
   for rr in range(2):
    train=concat(data[1-rr]);test=concat(data[rr]);cs=[]
    pt=np.linalg.inv(train['Gamma'])[:,0,0];pe=np.linalg.inv(test['Gamma'])[:,0,0]
    for cam in range(2):
     f,lf=train['cams'][:,cam,0],train['cams'][:,cam,1];g,lg=test['cams'][:,cam,0],test['cams'][:,cam,1]
     W=invsqrt((f[:,:2].conj().T@f[:,:2]).real/len(f));F=f[:,:2]@W;E=g[:,:2]@W
     rows=[]
     for lam in LAMS:
      wt=1/(lam+pt);we=1/(lam+pe);B=lam*f-lf;Be=lam*g-lg
      c=fit_resid(B,lam*F,wt);u=g@c;rp=lam*E-Be@c
      primal=np.sqrt(np.mean(abs(rp)**2*we[:,None],axis=0))
      dt=np.sqrt(np.mean(abs(E)**2*we[:,None],axis=0))
      old=dt[0]*primal[1]+dt[1]*primal[0]
      d=fit_sq(f,B,F,wt);q=g@d
      y=E+Be@d;rawsq=np.mean(abs(y)**2*we[:,None],axis=0)
      cancelled=4*np.mean((E.conj()*q).real,axis=0)
      esq=rawsq-cancelled
      # True exact square completion relies on actual stationarity. Negative empirical
      # values must remain visible and cannot be used as zero-error certificates.
      mat=(E.conj().T@u+q.conj().T@rp).real/len(E)
      ap=(E.conj().T@u).real/len(E)
      # Independent no-current bound from exact weak adjoint form:
      # scalar f-λq-Lq, flux -2D∇q, tflux=-2Di p q, D=1.
      rq=E-lam*q-lg@d
      gradnorm=np.einsum('ia,sij,ja->sa',d,test['E'][:,cam],d)
      _,weak,_=local_cost(rq,4*gradnorm,-2j*q[:,:,None]*P,test['Gamma'][:,None,:,:],P,lam)
      assert weak.min()>-1e-7
      weakd=np.sqrt(np.mean(weak,axis=0))
      weakerr=weakd[0]*primal[1]+weakd[1]*primal[0]
      err=None if esq.min()<0 else np.sqrt(esq[0])*primal[1]+np.sqrt(esq[1])*primal[0]
      # empirical stationarity defect of q: exact formula subtracts this zero-mean term
      defect=4*np.mean((q.conj()*(lg@d)).real+gradnorm,axis=0)
      rows.append([float(ap[0,1]-ap[1,0]),float(mat[0,1]-mat[1,0]),float(old),None if err is None else float(err),float(weakerr),*map(float,esq),*map(float,rawsq),*map(float,cancelled),*map(float,defect),*map(float,primal)])
     cs.append(rows)
    vals.append(cs)
   out.append(vals)
  return out
 point=calc();jk=[calc((r,c))for r in range(2)for c in range(N)]
 p=np.array(point,dtype=float);j=np.array(jk,dtype=float);avg=p.mean(1);jm=j.mean(2);se=np.sqrt((len(j)-1)/len(j)*((jm-jm.mean(0))**2).sum(0))
 def clean(d):
  if isinstance(d,list):return [clean(x)for x in d]
  if isinstance(d,float)and not np.isfinite(d):return None
  return d
 out=dict(scope='exact stationary adjoint square completion, same static archive, empirical plug-in not rigorous; no acquisitions',R=R,raw_sha256=shas,lambdas_engineering=LAMS,axes=['level','held_root','camera','lambda','columns'],columns=['primal_skew','corrected_skew','primal_error','square_completion_error_or_null','weak_joint_error','square_resid1','square_resid2','positive_norm1','positive_norm2','negative_cross1','negative_cross2','stationarity_defect1','stationarity_defect2','primal_dual1','primal_dual2'],root_points=point,root_mean=clean(avg.tolist()),chain_refit_jackknife_SE=clean(se.tolist()),all_delete_chain_root_points=jk)
 (HERE/f'R{R}_static_adjoint_square_completion.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine lambda10',p[1,:,:,2,:11].tolist(),'mean',avg[1,:,2,:11].tolist(),'SE',se[1,:,2,:11].tolist(),flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
