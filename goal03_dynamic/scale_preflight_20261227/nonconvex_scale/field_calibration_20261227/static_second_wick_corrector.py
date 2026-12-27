"""Second high Wick normal form from exact Gaussian OU expectation and true L.
Existing static snapshots only. Finite quadrature defines trial polynomial;
certification uses actual L, not approximate physical dynamics.
"""
from static_wick_high_corrector import prep,evaluate,sha,HERE
from static_wick_low_closure import batch as basebatch,concat
from wick_commutator_ou import precompute,avg_comm,second_corrector
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,drift
from static_hodge_energy_control_variate import prepare
from static_camera_time_modulus import candidate
from static_phase_skew_control_variate import fit
import numpy as np,json
def batch(M,X,pr,pre,p):
 z=basebatch(M,X,pr,pre);b=drift(M,X);a,c,la,lc,F2,F3=evaluate(X,b,pr)
 C=(la+lc-pr['cfg'][:,2]*(a+c)+F2+F3)[:,2]
 low=M.K<p['cut'];cov=(1/(M.K+M.m[0]))*(~low);st=p['calc_sums'](cov,np.zeros(M.N))
 CL,_=avg_comm(M,X*low,np.zeros_like(X),p,st)
 e,L=second_corrector(M,X,b,p);CH=C-CL;res=CH-(p['lam']*e-L)
 z.update(e2=e[:,None],le2=L[:,None],comm=C[:,None],CL=CL[:,None],CH=CH[:,None],res2=res[:,None])
 return z
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pr=prep(M);pre=prepare(M);p=precompute(M,pr);roots=[];shas=[]
 for seed in SEEDS[R]:
  src=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(src)==rec['sha256'];shas.append(rec['sha256']);arr=np.load(src)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    chains.append(concat([batch(M,arr[l,j:j+4,c,:],pr,pre,p)for j in range(0,arr.shape[1],4)]))
   levels.append(chains)
  roots.append(levels)
 lam=p['lam'];scale=np.sqrt(NOISE[9])
 def calc(skip=None):
  outcomes=[];diags=[]
  for lev in range(2):
   d=[[v for c,v in enumerate(roots[r][lev])if (r,c)!=skip]for r in range(2)]
   vals=[];ds=[]
   for rr in range(2):
    tr=concat(d[1-rr]);te=concat(d[rr]);rows=[]
    for var in range(3):
     f,lf=tr['f'],tr['lf'];g,lg=te['f'],te['lf']
     if var>=1:
      f=np.column_stack([f,tr['eta'][:,0]]);lf=np.column_stack([lf,tr['Le'][:,0]])
      g=np.column_stack([g,te['eta'][:,0]]);lg=np.column_stack([lg,te['Le'][:,0]])
     if var==2:
      f=np.column_stack([f,tr['e2']]);lf=np.column_stack([lf,tr['le2']]);g=np.column_stack([g,te['e2']]);lg=np.column_stack([lg,te['le2']])
     h=f[:,0]/scale;hh=g[:,0]/scale;wt=1/(lam+tr['pen']);we=1/(lam+te['pen']);c=candidate(f,lf,h,wt,lam)
     def obs(F,L,H,w):
      u=F@c;lu=L@c;r=lam*H-(lam*u-lu)
      return np.column_stack([abs(H-u)**2-(u.conj()*lu).real/lam,abs(r)**2*w/lam,abs(H-u)**2,-(u.conj()*lu).real/lam,abs(H)**2])
     a=obs(f,lf,h,wt);b=obs(g,lg,hh,we);co=fit(tr['LF'],a);cv=b-te['LF']@co
     rows.append(np.stack([b.mean(0),cv.mean(0)]))
    def diag(D):
     q=NOISE[9];w=1/((lam+D['pen'])*lam*q)
     C=D['comm'][:,0];CL=D['CL'][:,0];CH=D['CH'][:,0];r=D['res2'][:,0];a=D['e2'][:,0];la=D['le2'][:,0]
     return np.column_stack([abs(C)**2*w,abs(CL)**2*w,abs(CH)**2*w,2*(CL.conj()*CH).real*w,abs(r)**2*w,abs(a)**2/q,-(a.conj()*la).real/(lam*q)])
    a=diag(tr);b=diag(te);co=fit(tr['LF'],a);cv=b-te['LF']@co
    vals.append(rows);ds.append(np.stack([b.mean(0),cv.mean(0)]))
   outcomes.append(vals);diags.append(ds)
  return np.array(outcomes),np.array(diags)
 a,d=calc();jk=[calc((r,c))for r in range(2)for c in range(N)];j=np.array([x[0]for x in jk]);k=np.array([x[1]for x in jk]);avg=a.mean(1);dv=d.mean(1);jm=j.mean(2);km=k.mean(2)
 se=np.sqrt((len(j)-1)/len(j)*((jm-jm.mean(0))**2).sum(0));de=np.sqrt((len(k)-1)/len(k)*((km-km.mean(0))**2).sum(0))
 out=dict(scope='actual second normal-form trial using reference OU Wick conditional high part; no actual conditional distribution assertion or acquisitions',R=R,kappa=M.kap,raw_sha256=shas,lambda_engineering=lam,axes=['level','held_root','low/low+first/low+first+second','raw/controlled','columns'],columns=['Q','residual','target_difference','dirichlet_over_lambda','white_norm_squared'],root_points=a.tolist(),root_mean=avg.tolist(),chain_refit_jackknife_SE=se.tolist(),diagnostic_axes=['level','held_root','raw/controlled','columns'],diagnostic_columns=['commutator_squared','reference_low_projection_squared','reference_high_residual_squared','cross_low_high','actual_second_residual_squared','eta2_norm_squared','eta2_dirichlet_over_lambda'],diagnostic_root_points=d.tolist(),diagnostic_mean=dv.tolist(),diagnostic_chain_SE=de.tolist())
 (HERE/f'R{R}_static_second_wick_corrector.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine controlled closure',avg[1,:,1,:2].tolist(),'diag',dv[1,1].tolist(),flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
