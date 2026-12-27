"""Actual generator time-domain dual residual, no simulation. Gauss quadrature diagnostics only."""
from static_filtered_krylov_controlled_dual import batch,concat
from static_active_harmonic_graph import invsqrt
from static_hodge_energy_control_variate import prepare
from krylov_charge_third import prepare as prepare3
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N
from static_phase_skew_control_variate import fit
from scipy.linalg import expm
from numpy.polynomial.legendre import leggauss
from pathlib import Path
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
TIMES=(.02,.1,.5,1.)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def projected(f,lf):
 C=(f.conj().T@f).real/len(f);n=len(C)
 P=np.zeros((n,2));P[:2]=invsqrt(C[:2,:2])
 Z=np.eye(n)[:,2:]-P@(P.T@C[:,2:])
 Q=Z.T@C@Z;ev,V=np.linalg.eigh((Q+Q.T)/2);keep=ev>ev.max()*1e-8
 T=np.concatenate([P,Z@(V[:,keep]/np.sqrt(ev[keep]))],axis=1)
 F=f@T;LF=lf@T
 L=(F.conj().T@LF).real/len(F)
 e,V=np.linalg.eigh((L+L.T)/2)
 # Only the trial approximation is stabilized; certification always uses true L.
 A=(L-L.T)/2+(V*np.minimum(e,0))@V.T
 return T,A,float(e.max())
def observable(f,lf,pen,T,A,t,order):
 F=f@T;LF=lf@T;lam=1/t;w=1/(lam+pen);S=np.eye(len(A))[:,:2]
 Cend=expm(t*A)@S;Dend=expm(t*A.T)@S
 u=F@Cend;v=F@Dend;targets=F[:,:2]
 signed=(targets[:,0].conj()*u[:,1]-targets[:,1].conj()*u[:,0]).real
 correction=np.zeros(len(f));pa=np.zeros((len(f),2));ad=np.zeros_like(pa)
 nodes,weights=leggauss(order)
 rp=LF-F@A;y=2*lam*F-LF-F@A.T
 for s,ww in zip(t*(nodes+1)/2,weights*t/2):
  C=expm(s*A)@S;D=expm(s*A.T)@S;Drev=expm((t-s)*A.T)@S
  r=rp@C;vnow=F@D;yy=y@D;vq=F@Drev
  correction+=ww*(vq[:,0].conj()*r[:,1]-vq[:,1].conj()*r[:,0]).real
  pa+=ww*abs(r)**2*w[:,None]
  ad+=ww*(abs(yy)**2*w[:,None]-4*lam*abs(vnow)**2)
 ad+=2*(abs(v)**2-abs(targets)**2)
 return np.column_stack([signed,signed+correction,pa,ad])
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pre=prepare(M);pr3=prepare3(M);roots=[];shas=[]
 for seed in SEEDS[R]:
  p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rec['sha256'];shas.append(rec['sha256']);a=np.load(p)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    chunks=[batch(M,a[l,j:j+8,c,:],pre,pr3)for j in range(0,a.shape[1],8)]
    chains.append(concat(chunks))
   levels.append(chains)
  roots.append(levels)
 def calc(skip=None,order=16):
  out=[]
  for lev in range(2):
   data=[[v for c,v in enumerate(roots[r][lev])if (r,c)!=skip]for r in range(2)]
   vals=[]
   for rr in range(2):
    train=concat(data[1-rr]);test=concat(data[rr]);cs=[]
    pt=np.linalg.inv(train['Gamma'])[:,0,0];pe=np.linalg.inv(test['Gamma'])[:,0,0]
    for cam in range(2):
     f,lf=train['cams'][:,cam,0],train['cams'][:,cam,1];g,lg=test['cams'][:,cam,0],test['cams'][:,cam,1]
     T,A,e=projected(f,lf);rows=[]
     for t in TIMES:
      tr=observable(f,lf,pt,T,A,t,order);te=observable(g,lg,pe,T,A,t,order)
      coef=fit(train['controls'][:,cam],tr);cv=te-test['controls'][:,cam]@coef
      res=[]
      for x in (te,cv):
       z=x.mean(0);p=z[2:4];q=z[4:6]
       err=None if min(*p,*q)<0 else np.sqrt(2*np.e)*(np.sqrt(p[1]*q[0])+np.sqrt(p[0]*q[1]))
       res.append([*map(float,z[:2]),None if err is None else float(err),*map(float,p),*map(float,q),len(A),e])
      rows.append(res)
     cs.append(rows)
    vals.append(cs)
   out.append(vals)
  return out
 point=calc();p=np.array(point,float);low=np.array(calc(order=8),float)
 jk=np.array([calc((r,c))for r in range(2)for c in range(N)],float);avg=p.mean(1);jm=jk.mean(2);se=np.sqrt((len(jk)-1)/len(jk)*((jm-jm.mean(0))**2).sum(0))
 def clean(d):
  if isinstance(d,list):return [clean(x)for x in d]
  if isinstance(d,float)and not np.isfinite(d):return None
  return d
 out=dict(scope='time-domain true generator dual residual, same static snapshots, not certified stationary or quadrature; no dynamics',R=R,raw_sha256=shas,times_engineering=TIMES,axes=['level','held_root','camera','time','raw/controlled','columns'],columns=['trial_skew','corrected_skew','dual_integral_envelope_or_null','forward_integral1','forward_integral2','adjoint_integral1','adjoint_integral2','trial_basis_rank','max_raw_sym_eigen'],root_points=point,root_mean=clean(avg.tolist()),chain_refit_jackknife_SE=clean(se.tolist()),order8_vs16_absolute_difference=clean(abs(p-low).tolist()))
 (HERE/f'R{R}_static_time_domain_dual.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine controlled time',avg[1,:, :,1,:3].tolist(),'SE',se[1,:,:,1,:3].tolist(),flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
