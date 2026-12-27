"""Exact positive norm time modulus certificate, actual three camera shells.
All data from approved unordered static archive, no dynamics.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,drift
from static_active_hodge_projection import make_grad
from static_hodge_energy_control_variate import prepare,lap
from static_phase_skew_control_variate import fit
from static_charge_resolvent_residual import fit_resid
from krylov_charge_features import Lb
from krylov_charge_third import prepare as prep3,L2b
from filtered_second_charge_features import prepare as prep2,common
from pathlib import Path
from scipy.fft import fftn
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
PS=[(1,0,0),(-1,-1,0),(1,2,0)]
ALPHAS=(.5,1.,1.5)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def batch(M,X,pre,p3,p2):
 b=drift(M,X);Y=M.field(X);sq=M.modes(Y*Y);cube=M.modes(Y**3);sqfull=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
 B=M.field(b);LC=3*M.modes(Y*Y*B)+6*M.N*X
 lb=Lb(M,X,b,Y);l2b=L2b(M,X,b,Y,sqfull,p3,lb);co=common(M,X,b,p2)
 G,_=make_grad(M,X,Y,sq,cube);LF=np.einsum('san,sn->sa',G.conj(),b).real+lap(M,X,pre)
 Gam=np.einsum('sn,ni,nj->sij',abs(X)**2,M.keys,M.keys)
 assert np.linalg.eigvalsh(Gam).min()>0
 vals=[];pens=[];controls=[]
 for p in PS:
  pp=np.array(p);i=M.idx[p];part=pp-M.keys;ids=np.array([M.idx.get(tuple(z),-1)for z in part]);ok=ids>=0
  Z=np.zeros_like(X);Z[:,ok]=X[:,ids[ok]]
  radial=np.maximum(np.linalg.norm(M.keys,axis=1),np.linalg.norm(part,axis=1))*3/M.kap
  v=[X[:,i]];l=[b[:,i]];gr=[]
  e=np.zeros_like(X);e[:,i]=1;gr.append(e)
  for lo,hi in [(0,3),(3,6),(6,9.000001)]:
   mask=ok&(radial>=lo)&(radial<hi)
   for wt in (mask.astype(float),mask*(-9*np.sum(M.keys*part,axis=1))):
    v.append(np.sum(X*Z*wt,1));l.append(2*np.sum(b*Z*wt,1));gr.append(2*Z*wt)
  pos=part%M.P
  v.append(cube[:,i]);l.append(LC[:,i]);gr.append(3*sqfull[:,pos[:,0],pos[:,1],pos[:,2]])
  f=np.stack(v,1);lf=np.stack(l,1);c=np.stack(gr,1)
  E=np.einsum('sin,sjn->sij',c.conj(),c).real;L=np.einsum('si,sj->sij',f.conj(),lf).real
  control=L+L.transpose(0,2,1)+2*E;tri=np.triu_indices(len(v));controls.append(np.concatenate([LF,control[:,tri[0],tri[1]]],1))
  v.extend([b[:,i],lb[:,i]]);l.extend([lb[:,i],l2b[:,i]])
  for a,D,zz,beta,yy,ss,BB,C,MB,MC,YV in co:
   v.extend([BB[:,i],C[:,i]]);l.extend([MB[:,i],MC[:,i]])
  vals.append(np.stack([np.stack(v,1),np.stack(l,1)],1))
  pens.append(np.einsum('i,sij,j->s',pp,np.linalg.inv(Gam),pp))
 return dict(vals=np.stack(vals,1),pen=np.stack(pens,1),controls=np.stack(controls,1))
def concat(data):return {k:np.concatenate([v[k]for v in data])for k in data[0]}
def solve_quad(G,r):
 G=(G+G.T)/2;scale=np.sqrt(np.maximum(np.diag(G),1e-24));Z=G/scale[:,None]/scale[None,:];e,V=np.linalg.eigh(Z);keep=e>max(e.max()*1e-8,1e-10)
 return (V[:,keep]/e[keep])@(V[:,keep].T@(r/scale))/scale
def candidate(f,lf,h,w,lam):
 B=lam*f-lf
 C=(f.conj().T@f).real/len(f);L=(f.conj().T@lf).real/len(f);E=-(L+L.T)/2
 # Training-only positive projection of noisy form, never used for evaluation.
 sc=np.sqrt(np.maximum(np.diag(C),1e-24));ev,V=np.linalg.eigh(E/sc[:,None]/sc[None,:]);Ep=((V*np.maximum(ev,0))@V.T)*sc[:,None]*sc[None,:]
 Rg=(B.conj().T@(B*w[:,None])).real/len(B);rhs=(B.conj().T@(h*w)).real/len(B)
 fh=(f.conj().T@h).real/len(f)
 opts=[fit_resid(B,lam*h[:,None],w)[:,0]]
 for eta in (.01,.1,1.,10.,100.):opts.append(solve_quad(C+Ep/lam+eta*Rg/lam,fh+eta*rhs))
 def objective(c):
  u=f@c;rr=lam*h-B@c;Q=np.mean(abs(h-u)**2)+c@Ep@c/lam
  return np.sqrt(max(Q,0))+np.sqrt(np.mean(abs(rr)**2*w)/lam)
 return min(opts,key=objective)
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pre=prepare(M);p3=prep3(M);p2=prep2(M);roots=[];shas=[]
 for seed in SEEDS[R]:
  p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rec['sha256'];shas.append(rec['sha256']);a=np.load(p)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    chunks=[batch(M,a[l,j:j+8,c,:],pre,p3,p2)for j in range(0,a.shape[1],8)]
    chains.append(concat(chunks))
   levels.append(chains)
  roots.append(levels)
 lams=[M.kap**(2-alpha)for alpha in ALPHAS]+[10.,100.]
 def calc(skip=None):
  out=[]
  for lev in range(2):
   data=[[v for c,v in enumerate(roots[r][lev])if (r,c)!=skip]for r in range(2)]
   vals=[]
   for rr in range(2):
    train=concat(data[1-rr]);test=concat(data[rr]);cs=[]
    for ip,p in enumerate(PS):
     f,lf=train['vals'][:,ip,0],train['vals'][:,ip,1];g,lg=test['vals'][:,ip,0],test['vals'][:,ip,1]
     norm=np.sqrt(NOISE[int(9*np.dot(p,p))]);h=f[:,0]/norm;Hh=g[:,0]/norm;rows=[]
     for lam in lams:
      wt=1/(lam+train['pen'][:,ip]);we=1/(lam+test['pen'][:,ip])
      c=candidate(f,lf,h,wt,lam)
      def obs(F,L,H,w):
       u=F@c;lu=L@c;rr=lam*H-(lam*u-lu)
       return np.column_stack([abs(H-u)**2-(u.conj()*lu).real/lam,abs(rr)**2*w/lam,abs(H)**2,-(H.conj()*L[:,0]/norm).real/lam])
      tr=obs(f,lf,h,wt);te=obs(g,lg,Hh,we);coef=fit(train['controls'][:,ip],tr);cv=te-test['controls'][:,ip]@coef
      v=[]
      for y in (te,cv):
       z=y.mean(0);Q,err=z[:2]
       lo=None if min(Q,err)<0 else max(0,np.sqrt(Q)-np.sqrt(err))**2
       hi=None if min(Q,err)<0 else (np.sqrt(Q)+np.sqrt(err))**2
       v.append([*map(float,z),None if lo is None else float(lo),None if hi is None else float(hi)])
      rows.append(v)
     cs.append(rows)
    vals.append(cs)
   out.append(vals)
  return out
 point=calc();p=np.array(point,float);jk=np.array([calc((r,c))for r in range(2)for c in range(N)],float);avg=p.mean(1);jm=jk.mean(2);se=np.sqrt((len(jk)-1)/len(jk)*((jm-jm.mean(0))**2).sum(0))
 def clean(d):
  if isinstance(d,list):return [clean(x)for x in d]
  if isinstance(d,float)and not np.isfinite(d):return None
  return d
 # six real camera coordinates = 2 times complex norms; M²=2*[...] hence factor 4.
 total=4*avg[:,:,:, :,4:6].sum(1)
 tot_j=4*jm[...,4:6].sum(2);tot_se=np.sqrt((len(jk)-1)/len(jk)*((tot_j-tot_j.mean(0))**2).sum(0))
 out=dict(scope='exact time-even modulus population bound, actual static plug-ins only; three distinct shells by cubic lattice symmetry; no new acquisition',R=R,kappa=M.kap,raw_sha256=shas,lambdas_engineering=lams,alphas=ALPHAS,axes=['level','held_root','shell','lambda','raw/controlled','columns'],shells=PS,columns=['trial_Q','residual_dual_squared_over_lambda','white_norm_squared','white_dirichlet_over_lambda','M_complex_half_lower','M_complex_half_upper'],root_points=point,root_mean=clean(avg.tolist()),chain_refit_jackknife_SE=clean(se.tolist()),six_real_M2_bounds=clean(total.tolist()),six_real_M2_bound_chain_SE=clean(tot_se.tolist()))
 (HERE/f'R{R}_static_camera_time_modulus.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine total M² bounds',total[1].tolist(),'SE',tot_se[1].tolist(),flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
