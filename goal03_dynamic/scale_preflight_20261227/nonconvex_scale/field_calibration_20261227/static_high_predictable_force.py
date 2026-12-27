"""Forward/backward discounted high forcing and full low-pass bounds.
True stationary theorem; same approved static snapshots only.
"""
from static_wick_high_corrector import prep,evaluate,sha,HERE
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,drift
from static_active_hodge_projection import make_grad
from static_hodge_energy_control_variate import lap,prepare
from static_phase_skew_control_variate import fit
from static_charge_resolvent_residual import fit_resid
from static_krylov_square_completion import fit_sq
from krylov_charge_features import Lb
import numpy as np,json
def batch(M,X,pr,pre):
 b=drift(M,X);Y=M.field(X);sq=M.modes(Y*Y);cube=M.modes(Y**3)
 G,_=make_grad(M,X,Y,sq,cube);LF=np.einsum('san,sn->sa',G.conj(),b).real+lap(M,X,pre)
 a,c,la,lc,F2,F3=evaluate(X,b,pr);ip=pr['ip'];h=X[:,ip];lh=b[:,ip];llh=Lb(M,X,b,Y)[:,ip]
 i,j,I,J,K=[pr[z]for z in ('i','j','I','J','K')]
 d2=2*b[:,i]*X[:,j];d3=3*b[:,I]*X[:,J]*X[:,K]
 lf2=d2@pr['V2'];nhi=np.array([(np.maximum(M.K,M.K[ip])>=cut).sum()for cut in pr['cfg'][:,0]])
 lf3=d3@pr['V3']+lh[:,None]*pr['linF']+h[:,None]*(-M.u*nhi)
 gam=np.einsum('sn,ni,nj->sij',abs(X)**2,M.keys,M.keys);pen=np.linalg.inv(gam)[:,0,0]
 scale=np.sqrt(NOISE[9]);fs=[];ls=[];target=[];eta=[];Le=[]
 for j in (2,3):
  fs.append(np.stack([h,lh,a[:,j],c[:,j],F2[:,j],F3[:,j]],1)/scale)
  ls.append(np.stack([lh,llh,la[:,j],lc[:,j],lf2[:,j],lf3[:,j]],1)/scale)
  target.append((F2[:,j]+F3[:,j])/scale);eta.append((a[:,j]+c[:,j])/scale);Le.append((la[:,j]+lc[:,j])/scale)
 return dict(LF=LF,f=np.stack(fs,1),lf=np.stack(ls,1),target=np.stack(target,1),eta=np.stack(eta,1),Le=np.stack(Le,1),pen=pen)
def concat(xs):return {k:np.concatenate([v[k]for v in xs])for k in xs[0]}
def moment(data,i,lam,c,d):
 f=data['f'][:,i];lf=data['lf'][:,i];F=data['target'][:,i];eta=data['eta'][:,i];Le=data['Le'][:,i];w=1/(lam+data['pen'])
 B=lam*f-lf;Cp=F-(lam*eta-Le)
 u=f@c;q=f@d;r=F-B@c;y=F+B@d
 same=2*F-Cp
 return np.column_stack([abs(F)**2*w/lam,abs(eta)**2,-(eta.conj()*Le).real/lam,abs(Cp)**2*w/lam,abs(same)**2*w/lam-4*(F.conj()*eta).real/lam,abs(u)**2,abs(r)**2*w/lam,abs(q)**2,abs(y)**2*w/lam-4*(F.conj()*q).real/lam])
def calc_bounds(x):
 # Each is an upper square envelope; negative empirical input => null.
 def add(i,j):
  a=x[...,i];b=x[...,j];return np.where((a>=0)&(b>=0),(np.sqrt(np.maximum(a,0))+np.sqrt(np.maximum(b,0)))**2,np.nan)
 # full causal low-pass term eta+martingale orthogonal under exact stationarity
 a=x[...,1]+x[...,2];b=x[...,3];full=np.where((a>=0)&(b>=0),(np.sqrt(np.maximum(a,0))+np.sqrt(np.maximum(b,0)))**2,np.nan)
 return np.stack([x[...,0],add(1,3),full,add(1,4),add(5,6),add(7,8)],-1)
def clean(x):
 if isinstance(x,list):return [clean(v)for v in x]
 if isinstance(x,float)and not np.isfinite(x):return None
 return x
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pr=prep(M);pre=prepare(M);roots=[];shas=[]
 for seed in SEEDS[R]:
  p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rec['sha256'];shas.append(rec['sha256']);arr=np.load(p)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):chains.append(concat([batch(M,arr[l,j:j+8,c,:],pr,pre)for j in range(0,arr.shape[1],8)]))
   levels.append(chains)
  roots.append(levels)
 lams=pr['cfg'][2:4,2]
 def calc(skip=None):
  out=[]
  for lev in range(2):
   data=[[v for c,v in enumerate(roots[r][lev])if (r,c)!=skip]for r in range(2)]
   vals=[]
   for rr in range(2):
    train=concat(data[1-rr]);test=concat(data[rr]);rows=[]
    for i,lam in enumerate(lams):
     f=train['f'][:,i];lf=train['lf'][:,i];F=train['target'][:,i,None];w=1/(lam+train['pen']);B=lam*f-lf
     c=fit_resid(B,F,w)[:,0];d=fit_sq(f,B,F,w)[:,0]
     a=moment(train,i,lam,c,d);b=moment(test,i,lam,c,d);co=fit(train['LF'],a);cv=b-test['LF']@co
     rows.append(np.stack([b.mean(0),cv.mean(0)]))
    vals.append(rows)
   out.append(vals)
  return np.array(out)
 point=calc();jk=np.array([calc((r,c))for r in range(2)for c in range(N)]);avg=point.mean(1);jm=jk.mean(2);se=np.sqrt((len(jk)-1)/len(jk)*((jm-jm.mean(0))**2).sum(0))
 out=dict(scope='discounted actual high forcing norm, causal martingale identity, same static roots only, empirical plug-in',R=R,kappa=M.kap,raw_sha256=shas,lambdas_engineering=lams.tolist(),physical_cutoff=18,axes=['level','held_root','lambda','raw/controlled','columns'],columns=['direct_upper_squared','eta_norm_squared','eta_energy_over_lambda','forward_residual_dual_squared_over_lambda','same_eta_backward_square_completion','optimized_fwd_trial_norm_squared','optimized_fwd_residual_dual_squared_over_lambda','optimized_bwd_trial_norm_squared','optimized_bwd_residual_square_completion'],bound_columns=['direct_upper','explicit_forward_predictor_upper','explicit_full_lowpass_upper','same_eta_backward_predictor_upper','optimized_forward_predictor_upper','optimized_backward_predictor_upper'],root_points=point.tolist(),root_mean=avg.tolist(),chain_refit_jackknife_SE=se.tolist(),upper_envelopes=clean(calc_bounds(avg).tolist()))
 (HERE/f'R{R}_static_high_predictable_force.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine controlled raw moment',avg[1,:,1].tolist(),'upper',calc_bounds(avg)[1,:,1].tolist(),flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
