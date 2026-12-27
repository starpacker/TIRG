"""Cross-fitted real model joint charge/flux dual diagnostic, same static snapshots.
No simulation or confirmation; numerical envelopes are stationary-moment plug-ins.
"""
from static_active_hodge_projection import features,make_grad,fit
from static_hodge_energy_control_variate import prepare,lap
from static_charge_resolvent_residual import fit_resid
from static_active_harmonic_graph import LAMS,invsqrt
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,drift
from charge_joint_dual import local_cost
from pathlib import Path
from scipy.fft import fftn
from scipy.optimize import minimize
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
P=np.array([1.,0.,0.])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def batch(M,X,pre):
 b=drift(M,X);Y=M.field(X);sq=M.modes(Y*Y);cube=M.modes(Y**3)
 sqfull=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
 w=-M.g*M.K*sq
 G,_=make_grad(M,X,Y,sq,cube)
 gram=np.einsum('san,sbn->sab',G.conj(),G,optimize=True).real
 rhs=np.einsum('san,sn->sa',G.conj(),w).real
 LF=np.einsum('san,sn->sa',G.conj(),b).real+lap(M,X,pre)
 J=np.einsum('sn,sn->s',b.conj(),w).real-2*M.g*np.sum(M.K)*X[:,M.i0].real
 T=1j*X[:,:,None]*M.keys[None,:,:]
 Gamma=np.einsum('sni,snj->sij',T.conj(),T).real
 assert np.min(np.linalg.eigvalsh(Gamma))>0
 tw=np.einsum('sni,sn->si',T.conj(),w).real
 tg=np.einsum('sni,san->sia',T.conj(),G).real
 assert np.max(abs(tg))<1e-7
 s=np.sum(abs(X)**2,axis=1);Ls=2*np.sum((X.conj()*b).real,axis=1)+2*M.N
 cams=[];derivs=[]
 for cam in ['A','B']:
  f,c=features(M,X,cam,Y,sqfull,cube)
  lf=np.einsum('sjn,sn->sj',c,b);lf[:,-1]+=6*M.N*X[:,M.idx[(1,0,0)]]
  cams.append(np.stack([f,lf],axis=1))
  # Real-coordinate complexified gradient invariants: G=∇bar f·∇f, J=∇f·∇f.
  Gf=np.sum(abs(c)**2,axis=2);Jf=np.sum(c*c[:,:,::-1],axis=2)
  derivs.append(np.stack([Gf,Jf],axis=1))
 return dict(gram=gram,rhs=rhs,LF=LF,J=J,wn=np.sum(abs(w)**2,axis=1),Gamma=Gamma,tw=tw,s=s,Ls=Ls,cams=np.stack(cams,1),derivs=np.stack(derivs,1))
def concat(data):return {k:np.concatenate([v[k] for v in data]) for k in data[0]}
def current(data,theta):
 n=data['wn']-2*data['rhs']@theta+np.einsum('i,sij,j->s',theta,data['gram'],theta)
 assert n.min()>-1e-7
 gap=n-data['J']+data['LF']@theta
 return n,gap
def bounded(data,cam,a):
 f,lf=data['cams'][:,cam,0],data['cams'][:,cam,1]
 Gf,Jf=data['derivs'][:,cam,0].real,data['derivs'][:,cam,1]
 # ψ=f/(a sqrt(1+|f|²/a²)) has |ψ|<=1.
 s=abs(f)**2;Ls=2*(f.conj()*lf).real+2*Gf
 grad_s2=2*s*Gf+2*(f.conj()**2*Jf).real
 assert grad_s2.min()>-1e-5
 cross=f.conj()*Jf+f*Gf
 x=1+s/a[None]**2
 chi=1/(a[None]*np.sqrt(x))
 prime=-chi/(2*a[None]**2*x)
 second=3*chi/(4*a[None]**4*x*x)
 psi=chi*f;lpsi=chi*lf+f*(prime*Ls+second*grad_s2)+2*prime*cross
 assert abs(psi).max()<=1+1e-14
 return psi,lpsi
def matrixcost(data,rr,amp,n,lam):
 # cost matrix for columns r and flux amplitude F=amp*v_m
 b=-1j*rr[:,:,None]*P/lam+amp[:,:,None]*data['tw'][:,None,:]
 mat=data['Gamma']+np.outer(P,P)[None]/lam
 z=np.linalg.solve(mat,b.transpose(0,2,1)).transpose(0,2,1)
 raw=(rr.conj().T@rr/lam+amp.conj().T@(amp*n[:,None])).real/len(rr)
 ded=np.einsum('sai,sbi->ab',b.conj(),z).real/len(rr)
 cost=raw-ded
 return (cost+cost.T)/2
EPS_BUDGETS=(0.,1e-4,.01,.1,1.)
def solve_dual(data,F,psi,lpsi,n,lam):
 rr=np.concatenate([F,-(lam*psi-lpsi)],axis=1)
 amp=np.concatenate([np.zeros_like(F),2*psi],axis=1)
 M=matrixcost(data,rr,amp,n,lam)
 C=(M[2:,2:]+M[2:,2:].T)/2;scale=np.sqrt(np.maximum(np.diag(C),1e-30))
 Z=C/scale[:,None]/scale[None,:];e,V=np.linalg.eigh(Z);keep=e>e.max()*1e-8
 coef=-(V[:,keep]/e[keep])@(V[:,keep].T@(M[2:,:2]/scale[:,None]))/scale[:,None]
 # Optimize exact upper expression at declared gap budgets, not held outcomes.
 # Split coefficients into positive/negative parts, with ||q||∞<=||coef||_1.
 out=[coef]
 for eps in EPS_BUDGETS[1:]:
  cols=[]
  for j in range(2):
   p=M[2:,j];m=M[j,j];weight=2*np.sqrt(eps);nvar=len(p)
   def fun(x):
    d=x[:nvar]-x[nvar:]
    val=m+2*p@d+d@C@d
    assert val>-1e-9
    norm=np.sqrt(max(val,1e-30));g=(p+C@d)/norm
    return norm+weight*x.sum(),np.concatenate([g+weight,-g+weight])
   ini=np.r_[np.maximum(coef[:,j],0),np.maximum(-coef[:,j],0)]
   obj=minimize(fun,ini,jac=True,method='L-BFGS-B',bounds=[(0,None)]*(2*nvar),options={'maxiter':300,'ftol':1e-13,'gtol':1e-8})
   # Explicit compare to q=0 (always legal); training only.
   x=obj.x if obj.fun<=np.sqrt(m)+1e-9 else np.zeros(2*nvar)
   cols.append(x[:nvar]-x[nvar:])
  out.append(np.stack(cols,axis=1))
 return out
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pre=prepare(M);roots=[];shas=[]
 for seed in SEEDS[R]:
  p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rec['sha256'];shas.append(rec['sha256']);a=np.load(p)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    chunks=[batch(M,a[l,j:j+8,c,:],pre) for j in range(0,a.shape[1],8)]
    chains.append(concat(chunks))
   levels.append(chains)
  roots.append(levels)
 def calc(skip=None):
  out=[]
  for lev in range(2):
   data=[[v for c,v in enumerate(roots[r][lev]) if (r,c)!=skip]for r in range(2)]
   vals=[]
   for rr in range(2):
    train=concat(data[1-rr]);test=concat(data[rr])
    theta,rank=fit(train['gram'].mean(0),train['rhs'].mean(0))
    nt,gt=current(train,theta);ne,ge=current(test,theta)
    gap=ge.mean()
    cs=[]
    for cam in range(2):
     f,lf=train['cams'][:,cam,0],train['cams'][:,cam,1];g,lg=test['cams'][:,cam,0],test['cams'][:,cam,1]
     W=invsqrt((f[:,:2].conj().T@f[:,:2]).real/len(f));F=f[:,:2]@W;E=g[:,:2]@W
     a=np.maximum(3*np.sqrt(np.mean(abs(f)**2,axis=0)),1e-12);pt,lpt=bounded(train,cam,a);pe,lpe=bounded(test,cam,a)
     pent=np.linalg.inv(train['Gamma'])[:,0,0];pene=np.linalg.inv(test['Gamma'])[:,0,0]
     rows=[]
     for lam in LAMS:
      wt=1/(lam+pent);we=1/(lam+pene)
      c=fit_resid(lam*f-lf,lam*F,wt)
      u=g@c;rp=lam*E-(lam*g-lg)@c
      primal=np.sqrt(np.mean(abs(rp)**2*we[:,None],axis=0))
      dt=np.sqrt(np.mean(abs(E)**2*we[:,None],axis=0))
      old=dt[0]*primal[1]+dt[1]*primal[0]
      variants=[]
      for d in solve_dual(train,F,pt,lpt,nt,lam):
       q=pe@d;rq=E-(lam*pe-lpe)@d
       raw,cost,_=local_cost(rq,4*abs(q)**2*ne[:,None],2*q[:,:,None]*test['tw'][:,None,:],test['Gamma'][:,None,:,:],P,lam)
       assert cost.min()>-1e-8
       cmean=cost.mean(0);assert cmean.min()>=0
       dual=np.sqrt(cmean);rawdual=np.sqrt(raw.mean(0))
       qbound=np.sum(abs(d),axis=0)
       e0=dual[0]*primal[1]+dual[1]*primal[0];eraw=rawdual[0]*primal[1]+rawdual[1]*primal[0]
       slope=2*(qbound[0]*primal[1]+qbound[1]*primal[0])
       mat=(E.conj().T@u+q.conj().T@rp).real/len(E);approx=(E.conj().T@u).real/len(E);skew=mat[0,1]-mat[1,0]
       env=e0+slope*np.sqrt(gap) if gap>=0 else None
       margin=abs(skew)-e0;threshold=(margin/slope)**2 if margin>0 and slope>0 else 0.
       variants.append([float(approx[0,1]-approx[1,0]),float(skew),float(old),float(eraw),float(e0),float(slope),float(gap),None if env is None else float(env),float(threshold),*map(float,primal),*map(float,dual),*map(float,qbound),int(rank)])
      rows.append(variants)
     cs.append(rows)
    vals.append(cs)
   out.append(vals)
  return out
 point=calc()
 # For root-specific gap+envelope, use null if gap negative. Refit and preserve full root outputs.
 jk=[calc((r,c)) for r in range(2) for c in range(N)]
 p=np.array(point,dtype=float);j=np.array(jk,dtype=float)
 avg=np.mean(p,axis=1);jm=j.mean(2)
 se=np.sqrt((len(j)-1)/len(j)*((jm-jm.mean(0))**2).sum(0))
 def clean(d):
  if isinstance(d,list):return [clean(x)for x in d]
  if isinstance(d,float)and not np.isfinite(d):return None
  return d
 out=dict(scope='true stationary theorem, actual same static snapshots; finite step/burn and sampling not certified; no physics acquisitions',R=R,raw_sha256=shas,lambdas_engineering=LAMS,axes=['level','held_root','camera','lambda','train_gap_budget','columns'],train_gap_budgets=EPS_BUDGETS,columns=['primal_skew','corrected_skew','primal_envelope','joint_unprojected_zero_gap_envelope','joint_projected_zero_gap_envelope','sqrt_gap_multiplier','signed_gap_plugin','full_gap_envelope_or_null','gap_max_for_abs_sign_if_positive','primal_dual1','primal_dual2','adjoint_proxy_dual1','adjoint_proxy_dual2','q1_sup_bound','q2_sup_bound','hodge_rank'],root_points=point,root_mean=clean(avg.tolist()),chain_refit_jackknife_SE=clean(se.tolist()),all_delete_chain_root_points=jk)
 (HERE/f'R{R}_static_joint_bounded_dual_residual.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine lambda10',p[1,:,:,2,:,:9].tolist(),'mean',avg[1,:,2,:,:9].tolist(),'SE',se[1,:,2,:,:9].tolist(),flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
