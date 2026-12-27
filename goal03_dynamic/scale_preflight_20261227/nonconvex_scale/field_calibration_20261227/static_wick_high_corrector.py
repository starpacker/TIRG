"""Exact high-band free-OU Wick corrector, tested under actual stationary dynamics.
Same six archived static roots, no acquisition; actual moments are plug-ins only.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,drift
from static_active_hodge_projection import make_grad
from static_phase_skew_control_variate import fit
from static_hodge_energy_control_variate import prepare as prepLF,lap
from pathlib import Path
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
P=np.array([1,0,0])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def prep(M):
 k=M.keys;K=M.K;ip=M.idx[tuple(P)];C=1/(K+M.m[0]);part=P-k
 j=np.array([M.idx.get(tuple(v),-1)for v in part]);i=np.flatnonzero(j>=0);j=j[i]
 q2=-9*M.g*np.sum(k[i]*k[j],axis=1)
 ij=k[:,None,:]+k[None,:,:];R=M.R;tab=np.full((2*R+1,)*3,-1,int);tab[tuple((k+R).T)]=np.arange(M.N)
 kk=P-ij;ok=np.all(abs(kk)<=R,axis=2);km=np.full(ok.shape,-1);km[ok]=tab[tuple((kk[ok]+R).T)]
 I,J=np.nonzero(km>=0);Kk=km[I,J];q3=-M.u/6
 cuts=[18*M.kap,18*M.kap**2,36*M.kap**2]
 lams=[M.kap,100*M.kap];cfg=[];ref=[]
 W2=[];W3=[];V2=[];V3=[];linear=[];linF=[];lap3=[]
 for cut in cuts:
  m2=np.maximum(K[i],K[j])>=cut;m3=np.maximum.reduce([K[I],K[J],K[Kk]])>=cut
  mc=np.maximum(K,K[ip])>=cut
  for lam in lams:
   den2=lam+K[i]+K[j]+2*M.m[0];den3=lam+K[I]+K[J]+K[Kk]+3*M.m[0];denc=lam+2*K+K[ip]+3*M.m[0]
   f2=q2*m2;f3=q3*m3;w2=f2/den2;w3=f3/den3
   contraction=-3*q3*np.sum(mc*C/denc);cf=-3*q3*np.sum(mc*C)
   l3=6*q3*np.sum(mc/denc)
   gauss2=2*np.sum(w2*w2*C[i]*C[j]);gauss3=6*np.sum(w3*w3*C[I]*C[J]*C[Kk])
   en2=2*np.sum(w2*w2*C[i]*C[j]*(den2-lam));en3=6*np.sum(w3*w3*C[I]*C[J]*C[Kk]*(den3-lam))
   ref.append([gauss2,gauss3,en2,en3,2*np.sum(f2*f2*C[i]*C[j]),6*np.sum(f3*f3*C[I]*C[J]*C[Kk])])
   cfg.append([cut,cut/M.kap**2,lam,lam/M.kap**2]);W2.append(w2);W3.append(w3);V2.append(f2);V3.append(f3);linear.append(contraction);linF.append(cf);lap3.append(l3)
 return dict(i=i,j=j,I=I,J=J,K=Kk,ip=ip,cfg=np.array(cfg),ref=np.array(ref),W2=np.stack(W2,1),W3=np.stack(W3,1),V2=np.stack(V2,1),V3=np.stack(V3,1),linear=np.array(linear),linF=np.array(linF),lap3=np.array(lap3))
def evaluate(X,b,pr):
 i,j,I,J,K,ip=[pr[z]for z in ('i','j','I','J','K','ip')]
 pair=X[:,i]*X[:,j];trip=X[:,I]*X[:,J]*X[:,K]
 d2=2*b[:,i]*X[:,j];d3=3*b[:,I]*X[:,J]*X[:,K]
 eta2=pair@pr['W2'];eta3=trip@pr['W3']+X[:,ip,None]*pr['linear']
 LE2=d2@pr['W2'];LE3=d3@pr['W3']+b[:,ip,None]*pr['linear']+X[:,ip,None]*pr['lap3']
 F2=pair@pr['V2'];F3=trip@pr['V3']+X[:,ip,None]*pr['linF']
 return eta2,eta3,LE2,LE3,F2,F3
def batch(M,X,pr,pre):
 b=drift(M,X);Y=M.field(X);sq=M.modes(Y*Y);cube=M.modes(Y**3)
 G,_=make_grad(M,X,Y,sq,cube);LF=np.einsum('san,sn->sa',G.conj(),b).real+lap(M,X,pre)
 a,c,la,lc,F2,F3=evaluate(X,b,pr);eta=a+c;Le=la+lc;F=F2+F3
 lam=pr['cfg'][:,2];sigma2=NOISE[9];h=X[:,pr['ip'],None];Lh=b[:,pr['ip'],None];v=h+eta;Lv=Lh+Le
 low=Lh-F;comm=Le-lam*eta+F;res=low+comm
 assert np.max(abs(res-(Lh+Le-lam*eta)))<1e-8
 Gam=np.einsum('sn,ni,nj->sij',abs(X)**2,M.keys,M.keys)
 pen=np.linalg.inv(Gam)[:,0,0,None];w=1/(lam[None]+pen)
 # Algebraic exact stationary energy plug-ins. Signs retained.
 A=abs(a)**2/sigma2;C=abs(c)**2/sigma2;cross=2*(a.conj()*c).real/sigma2
 Heta=-(eta.conj()*Le).real/sigma2;Hv=-(v.conj()*Lv).real/sigma2
 Q=abs(eta)**2/sigma2+Hv/lam
 Ls=abs(low)**2*w/(lam*sigma2);Cs=abs(comm)**2*w/(lam*sigma2);Xs=2*(low.conj()*comm).real*w/(lam*sigma2)
 out=np.stack([np.broadcast_to(abs(h)**2/sigma2,Q.shape),A,C,cross,abs(eta)**2/sigma2,Heta,Hv,Q,abs(Lh)**2*w/(lam*sigma2),abs(F)**2*w/(lam*sigma2),Ls,Cs,Xs,abs(res)**2*w/(lam*sigma2)],axis=-1)
 return LF,out
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pr=prep(M);pre=prepLF(M);roots=[];shas=[]
 for seed in SEEDS[R]:
  p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rec['sha256'];shas.append(rec['sha256']);arr=np.load(p)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    z=[batch(M,arr[l,j:j+8,c,:],pr,pre)for j in range(0,arr.shape[1],8)]
    chains.append([np.concatenate([x[k]for x in z])for k in range(2)])
   levels.append(chains)
  roots.append(levels)
 def calc(skip=None):
  out=[]
  for lev in range(2):
   data=[[v for c,v in enumerate(roots[r][lev])if (r,c)!=skip]for r in range(2)]
   vals=[]
   for rr in range(2):
    train=[np.concatenate([v[k]for v in data[1-rr]])for k in range(2)];test=[np.concatenate([v[k]for v in data[rr]])for k in range(2)]
    Z=train[1].reshape(len(train[1]),-1);T=test[1].reshape(len(test[1]),-1)
    w=fit(train[0],Z);cv=(T-test[0]@w).reshape(test[1].shape)
    vals.append(np.stack([test[1].mean(0),cv.mean(0)]))
   out.append(vals)
  return np.array(out)
 point=calc();jk=np.array([calc((r,c))for r in range(2)for c in range(N)]);avg=point.mean(1);jm=jk.mean(2);se=np.sqrt((len(jk)-1)/len(jk)*((jm-jm.mean(0))**2).sum(0))
 ref=pr['ref']/NOISE[9]
 def envelopes(x):
  q=x[...,7];z=x[...,13];good=(q>=0)&(z>=0);out=np.full(q.shape+(2,),np.nan)
  out[good,0]=np.maximum(0,np.sqrt(q[good])-np.sqrt(z[good]))**2;out[good,1]=(np.sqrt(q[good])+np.sqrt(z[good]))**2
  return out
 def clean(x):
  if isinstance(x,list):return [clean(v)for v in x]
  if isinstance(x,float)and not np.isfinite(x):return None
  return x
 out=dict(scope='explicit Wick high-band normal form; actual continuous generator, true stationary identities estimated on existing static archive, no acquisition',R=R,kappa=M.kap,raw_sha256=shas,configs_columns=['Kcut_eng','Kcut_phys','lambda_eng','lambda_phys'],configs=pr['cfg'].tolist(),gaussian_reference_columns=['eta2_norm2','eta3_norm2','eta2_energy','eta3_energy','F2_norm2','F3_norm2'],gaussian_reference_white=ref.tolist(),axes=['level','held_root','raw/controlled','config','columns'],columns=['white_norm2','eta2_norm2','eta3_norm2','eta_cross','eta_norm2','eta_energy','v_energy','trial_Q','raw_drift_weighted_over_lambda','high_force_weighted_over_lambda','low_residual_weighted_over_lambda','commutator_residual_weighted_over_lambda','low_comm_cross','actual_residual_weighted_over_lambda'],root_points=point.tolist(),root_mean=avg.tolist(),chain_refit_jackknife_SE=se.tolist(),complex_half_M2_envelope=clean(envelopes(avg).tolist()))
 (HERE/f'R{R}_static_wick_high_corrector.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine controlled config eta,Q,low,comm,cross,res',avg[1,1,:, [4,7,10,11,12,13]].T.tolist(),flush=True)
def check():
 r,h=PARAM[3];M=FieldStrang(3,r,h,H).model;pr=prep(M);k=np.arange(M.N)-M.i0;X=(.04*np.cos(k)+.03j*np.sin(k))[None];B0=-(M.K+M.m[0])*X
 a,c,la,lc,f2,f3=evaluate(X,B0,pr)
 e2=abs(pr['cfg'][:,2]*a-la-f2).max();e3=abs(pr['cfg'][:,2]*c-lc-f3).max()
 print('exact OU Wick diagonal correction max errors',e2,e3,flush=True);assert max(e2,e3)<1e-10
if __name__=='__main__':
 check()
 for R in PARAM:run(R)
