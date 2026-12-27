"""No-current-error certificate: stationary adjoint residual square completion.
No new physical calls. Actual snapshots, two independent roots; finite sample plug-ins only.
"""
from static_active_hodge_projection import features,make_grad
from static_hodge_energy_control_variate import lap,prepare
from static_phase_skew_control_variate import fit
from static_active_harmonic_graph import LAMS,invsqrt
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,drift
from static_charge_resolvent_residual import fit_resid
from krylov_charge_features import target_L2,Lb
from krylov_charge_third import prepare as prepare3,L2b,third_targets
from filtered_charge_features import filtered
from filtered_second_charge_features import prepare as prep2,common as common2,second_filtered
from pathlib import Path
from scipy.fft import fftn
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
P=np.array([1.,0.,0.])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def batch(M,X,pre,pre3,pre2):
 b=drift(M,X);Y=M.field(X);cube=M.modes(Y**3);sqfull=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
 sq=M.modes(Y*Y);gg,_=make_grad(M,X,Y,sq,cube)
 LF=np.einsum('san,sn->sa',gg.conj(),b).real+lap(M,X,pre)
 Gamma=np.einsum('sn,ni,nj->sij',abs(X)**2,M.keys,M.keys)
 assert np.linalg.eigvalsh(Gamma).min()>0
 cams=[];controls=[]
 lb=Lb(M,X,b,Y);l2b=L2b(M,X,b,Y,sqfull,pre3,lb)
 data2=common2(M,X,b,pre2)
 for cam in ['A','B']:
  f,c=features(M,X,cam,Y,sqfull,cube);lf=np.einsum('sjn,sn->sj',c,b);lf[:,-1]+=6*M.N*X[:,M.idx[(1,0,0)]]
  l2=target_L2(M,X,b,Y,sqfull,cam)
  l3=third_targets(M,X,b,Y,sqfull,pre3,cam,lb,l2b)
  hf,hlf=filtered(M,X,b,cam)
  sf,slf=second_filtered(M,data2,cam)
  E=np.einsum('sin,sjn->sij',c.conj(),c).real
  L=np.einsum('si,sj->sij',f.conj(),lf).real
  z=L+L.transpose(0,2,1)+2*E
  tri=np.triu_indices(f.shape[1])
  controls.append(np.concatenate([LF,z[:,tri[0],tri[1]]],axis=1))
  cams.append(np.stack([np.concatenate([f,lf[:,:2],l2,hf,sf],1),np.concatenate([lf,l2,l3,hlf,slf],1)],axis=1))
 return dict(cams=np.stack(cams,1),Gamma=Gamma,controls=np.stack(controls,1))
def concat(data):return {k:np.concatenate([v[k]for v in data]) for k in data[0]}
def fit_sq(f,B,F,w):
 H=(B.conj().T@(B*w[:,None])).real/len(B)
 rhs=((B.conj().T@(F*w[:,None]))-2*f.conj().T@F).real/len(B)
 scale=np.sqrt(np.maximum(np.diag(H),1e-30));G=H/scale[:,None]/scale[None,:];ev,V=np.linalg.eigh((G+G.T)/2);keep=ev>ev.max()*1e-8
 return -(V[:,keep]/ev[keep])@(V[:,keep].T@(rhs/scale[:,None]))/scale[:,None]
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pre=prepare(M);pre3=prepare3(M);pre2=prep2(M);roots=[];shas=[]
 for seed in SEEDS[R]:
  p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rec['sha256'];shas.append(rec['sha256']);a=np.load(p)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    chunks=[batch(M,a[l,j:j+8,c,:],pre,pre3,pre2)for j in range(0,a.shape[1],8)]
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
      c=fit_resid(B,lam*F,wt);d=fit_sq(f,B,F,wt)
      def observable(f,B,F,w):
       u=f@c;rp=lam*F-B@c;q=f@d;y=F+B@d
       m=(F[:,0].conj()*u[:,1]-F[:,1].conj()*u[:,0]).real
       corr=(q[:,0].conj()*rp[:,1]-q[:,1].conj()*rp[:,0]).real
       rp2=abs(rp)**2*w[:,None]
       # signed exact square-completion upper integrand, do not clip
       ys=abs(y)**2*w[:,None]-4*(F.conj()*q).real
       tgt=abs(F)**2*w[:,None]
       return np.column_stack([m,m+corr,rp2,ys,tgt])
      tr=observable(f,B,F,wt);te=observable(g,Be,E,we)
      coef=fit(train['controls'][:,cam],tr);cv=te-test['controls'][:,cam]@coef
      vals2=[]
      for v in [te,cv]:
       m=v.mean(0);pr=m[2:4];ys=m[4:6];tg=m[6:8]
       old=None if min(*pr,*tg)<0 else np.sqrt(pr[1]*tg[0])+np.sqrt(pr[0]*tg[1])
       err=None if min(*pr,*ys)<0 else np.sqrt(pr[1]*ys[0])+np.sqrt(pr[0]*ys[1])
       vals2.append([float(m[0]),float(m[1]),None if old is None else float(old),None if err is None else float(err),*map(float,pr),*map(float,ys),*map(float,tg)])
      rows.append(vals2)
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
 out=dict(scope='exact stationary adjoint square completion, same static archive, empirical plug-in not rigorous; no acquisitions',R=R,raw_sha256=shas,lambdas_engineering=LAMS,axes=['level','held_root','camera','lambda','raw/controlled','columns'],columns=['primal_skew','corrected_skew','primal_error','square_completion_error_or_null','primal_dual_squared1','primal_dual_squared2','square_resid1','square_resid2','target_dual_squared1','target_dual_squared2'],root_points=point,root_mean=clean(avg.tolist()),chain_refit_jackknife_SE=clean(se.tolist()),all_delete_chain_root_points=jk)
 (HERE/f'R{R}_static_filtered_second_controlled_dual.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine lambda10',p[1,:,:,2,:,:].tolist(),'mean',avg[1,:,2,:,:].tolist(),'SE',se[1,:,2,:,:].tolist(),flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
