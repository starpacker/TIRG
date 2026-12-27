"""Exact time-integrated residual trial optimization on existing static archive.
No dynamic acquisitions; all time integrals analytic sums of exponentials.
"""
from static_time_domain_dual import projected,TIMES
from static_filtered_krylov_controlled_dual import batch,concat
from static_hodge_energy_control_variate import prepare
from krylov_charge_third import prepare as prepare3
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N
from static_phase_skew_control_variate import fit
from pathlib import Path
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
RATE_T=(0.,.1,.5,1.5,4.,12.,36.,108.)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def integ(x,t):
 x=np.asarray(x,float);return np.divide(-np.expm1(-x*t),x,out=np.full_like(x,t),where=x!=0)
def grams(F,L,w):
 C=(F.conj().T@F).real/len(F)
 W=(F.conj().T@(F*w[:,None])).real/len(F)
 J=(F.conj().T@(L*w[:,None])).real/len(F)
 K=(L.conj().T@(L*w[:,None])).real/len(F)
 return C,W,J,K
def solve_trial(F,L,pen,t,adj=False):
 lam=1/t;rate=np.array(RATE_T)/t;C,W,J,K=grams(F,L,1/(lam+pen));n=len(C);m=len(rate)
 tau=integ(rate[:,None]+rate[None,:],t)
 blocks=np.empty((m,m,n,n))
 for i,a in enumerate(rate):
  for j,b in enumerate(rate):
   if adj:
    x=2*lam+a;y=2*lam+b
    G=x*y*W-x*J-y*J.T+K-4*lam*C
    blocks[i,j]=tau[i,j]*G+2*np.exp(-(a+b)*t)*C
   else:blocks[i,j]=tau[i,j]*(K+a*J+b*J.T+a*b*W)
 # coefficient vector X0=E+sum free X_l, X_l=-free X_l; exact initial target
 H=blocks[0,0][None,None]+blocks[1:,1:]-blocks[0,1:][None]-blocks[1:,0][:,None]
 H=H.transpose(0,2,1,3).reshape((m-1)*n,(m-1)*n);H=(H+H.T)/2
 S=np.eye(n)[:,:2];rhs=((blocks[0,0][None]-blocks[1:,0])@S).reshape((m-1)*n,2)
 scale=np.sqrt(np.maximum(np.diag(H),1e-24));Z=H/scale[:,None]/scale[None,:];e,V=np.linalg.eigh((Z+Z.T)/2)
 # Empirical negative or poorly identified directions omitted in fitting only.
 keep=e>max(1e-8*e.max(),1e-10)
 coef=-(V[:,keep]/e[keep])@(V[:,keep].T@(rhs/scale[:,None]))/scale[:,None]
 free=coef.reshape(m-1,n,2)
 out=np.concatenate([(S+free.sum(0))[None],-free],axis=0)
 assert np.max(abs(out.sum(0)-S))<1e-8
 return out,float(e.min()),int(keep.sum())
def observable(F,L,pen,t,U,Q):
 lam=1/t;rate=np.array(RATE_T)/t;tw=integ(rate[:,None]+rate[None,:],t)
 tc=np.exp(-np.minimum(rate[:,None],rate[None,:])*t)*integ(abs(rate[:,None]-rate[None,:]),t)
 S=F[:,:2];u=np.einsum('bn,ani->bai',F,U);q=np.einsum('bn,ani->bai',F,Q)
 r=np.einsum('bn,ani->bai',L,U)+u*rate[None,:,None]
 y=(2*lam+rate[None,:,None])*q-np.einsum('bn,ani->bai',L,Q)
 w=1/(lam+pen);ue=np.einsum('bai,a->bi',u,np.exp(-rate*t));qe=np.einsum('bai,a->bi',q,np.exp(-rate*t))
 signed=(S[:,0].conj()*ue[:,1]-S[:,1].conj()*ue[:,0]).real
 corr=np.einsum('ba,ac,bc->b',q[:,:,0].conj(),tc,r[:,:,1]).real-np.einsum('ba,ac,bc->b',q[:,:,1].conj(),tc,r[:,:,0]).real
 pa=np.einsum('bai,ac,bci->bi',r.conj(),tw,r).real*w[:,None]
 ad=np.einsum('bai,ac,bci->bi',y.conj(),tw,y).real*w[:,None]-4*lam*np.einsum('bai,ac,bci->bi',q.conj(),tw,q).real+2*(abs(qe)**2-abs(S)**2)
 return np.column_stack([signed,signed+corr,pa,ad])
def check():
 # Deterministic exact integration audit, independent Gauss rule high order.
 from numpy.polynomial.legendre import leggauss
 rng=np.random.default_rng(2712);F=rng.normal(size=(17,4))+1j*rng.normal(size=(17,4));L=rng.normal(size=F.shape)+1j*rng.normal(size=F.shape);pen=rng.uniform(.1,3,size=17);t=.12
 U=rng.normal(size=(len(RATE_T),4,2));Q=rng.normal(size=U.shape)
 for C in [U,Q]:C[0]=np.eye(4)[:,:2]-C[1:].sum(0)
 ana=observable(F,L,pen,t,U,Q);rates=np.array(RATE_T)/t;lam=1/t;target=F[:,:2]
 ue=F@np.einsum('a,ani->ni',np.exp(-rates*t),U);qe=F@np.einsum('a,ani->ni',np.exp(-rates*t),Q)
 m=(target[:,0].conj()*ue[:,1]-target[:,1].conj()*ue[:,0]).real;p=np.zeros((len(F),2));q=np.zeros_like(p);cor=np.zeros(len(F));nodes,weights=leggauss(128)
 for s,w in zip((nodes+1)*t/2,weights*t/2):
  a=np.exp(-rates*s);ar=np.exp(-rates*(t-s));ut=np.einsum('a,ani->ni',a,U);qt=np.einsum('a,ani->ni',a,Q)
  R=L@ut+F@np.einsum('a,ani->ni',a*rates,U);Y=(2*lam*F-L)@qt+F@np.einsum('a,ani->ni',a*rates,Q);v=F@qt;vr=F@np.einsum('a,ani->ni',ar,Q)
  p+=w*abs(R)**2/(lam+pen[:,None]);q+=w*(abs(Y)**2/(lam+pen[:,None])-4*lam*abs(v)**2)
  cor+=w*(vr[:,0].conj()*R[:,1]-vr[:,1].conj()*R[:,0]).real
 q+=2*(abs(qe)**2-abs(target)**2)
 num=np.column_stack([m,m+cor,p,q]);err=np.max(abs(ana-num)/(1+abs(ana)));print('time integral closed form relative audit',err,flush=True);assert err<1e-8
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
     T,A,e=projected(f,lf);F,L=f@T,lf@T;E,LE=g@T,lg@T;rows=[]
     for t in TIMES:
      U,emin,k=solve_trial(F,L,pt,t,False);Q,qmin,kq=solve_trial(F,L,pt,t,True)
      tr=observable(F,L,pt,t,U,Q);te=observable(E,LE,pe,t,U,Q)
      coef=fit(train['controls'][:,cam],tr);cv=te-test['controls'][:,cam]@coef
      res=[]
      for x in (te,cv):
       z=x.mean(0);p=z[2:4];q=z[4:6]
       err=None if min(*p,*q)<0 else np.sqrt(2*np.e)*(np.sqrt(p[1]*q[0])+np.sqrt(p[0]*q[1]))
       res.append([*map(float,z[:2]),None if err is None else float(err),*map(float,p),*map(float,q),len(A),emin,qmin,k,kq])
      rows.append(res)
     cs.append(rows)
    vals.append(cs)
   out.append(vals)
  return out
 point=calc();p=np.array(point,float)
 jk=np.array([calc((r,c))for r in range(2)for c in range(N)],float);avg=p.mean(1);jm=jk.mean(2);se=np.sqrt((len(jk)-1)/len(jk)*((jm-jm.mean(0))**2).sum(0))
 def clean(d):
  if isinstance(d,list):return [clean(x)for x in d]
  if isinstance(d,float)and not np.isfinite(d):return None
  return d
 out=dict(scope='exact temporal integral, direct trial residual optimization, actual same static snapshots; not certified stationary; no dynamics',R=R,raw_sha256=shas,times_engineering=TIMES,rate_times=RATE_T,axes=['level','held_root','camera','time','raw/controlled','columns'],columns=['trial_skew','corrected_skew','dual_integral_envelope_or_null','forward_integral1','forward_integral2','adjoint_integral1','adjoint_integral2','trial_basis_rank','fwd_fit_min_eig','adj_fit_min_eig','fwd_fit_rank','adj_fit_rank'],root_points=point,root_mean=clean(avg.tolist()),chain_refit_jackknife_SE=clean(se.tolist()))
 (HERE/f'R{R}_static_exponential_time_dual.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine controlled',avg[1,:,:,1,:3].tolist(),'SE',se[1,:,:,1,:3].tolist(),flush=True)
if __name__=='__main__':
 check()
 for R in PARAM:run(R)
