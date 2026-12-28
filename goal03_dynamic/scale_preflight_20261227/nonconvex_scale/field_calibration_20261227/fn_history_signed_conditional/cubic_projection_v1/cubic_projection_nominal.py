"""Known Gibbs static quadrature only. Exact finite cubic projector, nominal moments."""
import pathlib,sys,json,hashlib,itertools,collections,time
import numpy as np
OUT=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(OUT.parent.parent))
from passive_conditional_high_dual_qmc import *
from passive_conditional_dual_shell_R5 import expanded
OUT=pathlib.Path(__file__).resolve().parent;PARENT=OUT.parent;BASE=PARENT.parent
R=5;M=FieldStrang(R,PARAM[R][0],0,H).model;eta=9+PARAM[R][0]
pre=list(setup(M));ip,iq,il=pre[:3];pre[3]=pre[3]*((ip!=M.i0)&(iq!=M.i0)&(il!=M.i0))[None,:];ex=expanded(M,pre)
G48=[(p,s)for p in itertools.permutations(range(3))for s in itertools.product((-1,1),repeat=3)]
def transf(p,T):
 perm,sg=T;return tuple(sg[i]*p[perm[i]]for i in range(3))
def neg(ps):return tuple(tuple(-v for v in p)for p in ps)
def orbit(cam):
 cnt=collections.Counter()
 for T in G48:
  ps=tuple(transf(p,T)for p in CAM[cam]);cnt[min(ps,neg(ps))]+=1
 assert len(cnt)==12 and set(cnt.values())=={4}
 return sorted(cnt),cnt
def mapping(T):return np.array([M.idx[transf(tuple(k),T)]for k in M.keys])
def dual_source(Y,P,A,spline,beta):
 _,G=get(M,Y,ex);G=G[:,:len(ex[3]),:];G[:,:,M.i0]=0
 phi=np.einsum('nki,ni->nk',G,Y.conj()).real/3;Lp=np.einsum('nki,ni->nk',G,P.conj()).real
 x=Y[:,M.i0].real;Fg=-np.einsum('ni,ni->n',A,P.conj()).real;Ux=-P[:,M.i0].real
 Fchi=Fg+spline(x,1)-spline(x)*Ux
 return phi@beta,Fchi-Lp@beta,Fg,np.einsum('nki,k->ni',G,beta)
def fields(Y,B,P,Bw):
 passive=[];active=[];weak=[]
 cuts=sorted(set([45,min(90,int(M.K.max())),int(M.K.max())]))
 for cut in cuts:
  mask=(M.K<=cut)&(M.K>0);ns=int(mask.sum())
  F,FP,FB,FW=M.field(np.stack([Y*mask,P*mask,B*mask,Bw*mask]))
  Q,QP,QB,QW=M.modes(np.stack([F**3,F*F*FP,F*F*FB,F*F*FW]))
  lap=-M.u*ns*Y
  sq=fftn(F*F,axes=(-3,-2,-1))/M.P**3
  passive.append((-M.u/6*Q,-M.u/2*QP+lap,-M.u/2*QB+lap,sq));weak.append((-M.u/6*Q,-M.u/2*QP+lap,-M.u/2*QW+lap,sq))
  mask=M.K<=cut;Xs=Y*mask
  F,KF,FP,KFP=M.field(np.stack([Xs,Xs*M.K,P*mask,P*mask*M.K]))
  sq,ab,sp,ap=M.modes(np.stack([F*F,F*KF,F*FP,FP*KF+F*KFP]))
  active.append((M.g*(ab-.5*M.K*sq),M.g*(ap-M.K*sp),Xs))
 return passive,active,weak
def oriented_evaluate(Y,B,cam,ps):
 # Identical direct expression, evaluated on the transformed camera triad.
 ids=[M.idx[tuple(p)]for p in ps];z=Y[:,ids]/S;b=B[:,ids]/S;rates=M.K[ids]+M.m[0];db=b+z*rates
 n=CLOSURE[cam];k=abs(n);w=np.where(n>0,z,z.conj());bw=np.where(n>0,b,b.conj());dw=np.where(n>0,db,db.conj())
 v=w**k[None,:];g=np.prod(v,axis=1).real
 grad=np.stack([k[i]*w[:,i]**(k[i]-1)*np.prod(v[:,np.arange(3)!=i],axis=1)for i in range(3)],axis=1)
 dl_g=np.real(np.sum(grad*dw,axis=-1));f=abs(z)**2;dlf=2*np.real(z.conj()*db);om=np.dot(k,rates)
 out=[]
 for i,j in PAIRS:
  if j==3:
   a=(om-2*rates[i])/(om+2*rates[i]);bet=4*D[i]*(1+a*(1+k[i]))/om
   direct=((1-a)*f[:,i]-bet)*dl_g-(1+a)*g*dlf[:,i]
  else:
   a=(rates[j]-rates[i])/(rates[i]+rates[j]);bet=2*D[j]*(a-1)/rates[i];gam=2*D[i]*(a+1)/rates[j]
   direct=((1-a)*f[:,i]-gam)*dlf[:,j]-((1+a)*f[:,j]+bet)*dlf[:,i]
  out.append(direct)
 return np.stack(out,1)
def project_terms(Y,B,P,cam,ps,globalpass,globalact):
 ids=[M.idx[p]for p in ps];ps=np.asarray(ps,int);N=len(Y);rates=tuple(float(M.K[k]+M.m[0])for k in ids)
 Z=Y[:,ids]/S;x=to_real(Z);p=to_real(P[:,ids]/S);b=to_real(B[:,ids]/S)
 a=float(M.m[0]-M.rs[0]);parts=[(to_real(a*Z),to_real(a*P[:,ids]/S),to_real(a*B[:,ids]/S),np.broadcast_to(a*np.eye(6),(N,6,6)).copy())];last=None
 for q,qp,qb,sq in globalpass:
  dr=to_real(q[:,ids]/S);lp=to_real(qp[:,ids]/S);lt=to_real(qb[:,ids]/S)
  J=np.empty((N,6,6))
  for j,q0 in enumerate(ps):
   d1=(ps-q0)%M.P;d2=(ps+q0)%M.P
   a1=-M.u/2*sq[:,d1[:,0],d1[:,1],d1[:,2]];a2=-M.u/2*sq[:,d2[:,0],d2[:,1],d2[:,2]]
   J[:,:,2*j]=to_real((a1+a2)*(S[j]/S));J[:,:,2*j+1]=to_real(1j*(a1-a2)*(S[j]/S))
  cur=(dr,lp,lt,J);parts.append(cur if last is None else tuple(a-b for a,b in zip(cur,last)));last=cur
 act=[];last=None
 for q,qp,Xs in globalact:
  dr=to_real(q[:,ids]/S);lp=to_real(qp[:,ids]/S);J=np.empty((N,6,6))
  for j,q0 in enumerate(ps):
   def v(t):
    ds=ps-t;ix=np.array([M.idx.get(tuple(z),-1)for z in ds]);cc=np.zeros((N,3),complex);ok=ix>=0;cc[:,ok]=Xs[:,ix[ok]]
    return M.g*(9*np.dot(t,t)+9*np.sum(ds*ds,axis=1)-M.K[ids])*cc
   a1=v(q0);a2=v(-q0)
   J[:,:,2*j]=to_real((a1+a2)*(S[j]/S));J[:,:,2*j+1]=to_real(1j*(a1-a2)*(S[j]/S))
  cur=(dr,lp,J);act.append(cur if last is None else tuple(a-b for a,b in zip(cur,last)));last=cur
 lf=[];lp=[];lt=[]
 for fun in lowfun(cam):
  v=np.stack([np.broadcast_to(q,(N,))for q in fun(*x.T)],axis=1);lf.append(v[:,0]);lp.append(np.sum(v[:,1:7]*p,axis=1)+v[:,7]);lt.append(np.sum(v[:,1:7]*b,axis=1)+v[:,7])
 lf=np.stack(lf,1);lp=np.stack(lp,1);lt=np.stack(lt,1)
 xr=np.sum(x*x,axis=1);LRp=np.sum(2*x*p,axis=1)+4*D.sum();z0=Y[:,M.i0].real;zP=P[:,M.i0].real
 lpodd=lp*z0[:,None]+lf*zP[:,None]
 Q=[];T=[];ACT=[]
 for fun in basis(cam,rates):
  y=np.stack([np.broadcast_to(v,(N,))for v in fun(*x.T)],axis=1);C=y[:,:6];Jc=y[:,6:42].reshape(N,6,6);lap=y[:,42:]
  LCp=np.einsum('nij,nj->ni',Jc,p)+lap;LCt=np.einsum('nij,nj->ni',Jc,b)+lap
  pp=[];tt=[]
  for dr,Lp,Lt,J in parts:
   cr=2*np.einsum('nij,nij,j->ni',Jc,J,np.repeat(D,2))
   pp.append((LCp*dr+C*Lp+cr).reshape(N,3,2).sum(2));tt.append((LCt*dr+C*Lt+cr).reshape(N,3,2).sum(2))
  Q.append(np.c_[np.concatenate(pp,1),lp]);T.append(np.c_[np.concatenate(tt,1),lt])
  p1=[];pR=[]
  for dr,Lp,J in act:
   cr=2*np.einsum('nij,nij,j->ni',Jc,J,np.repeat(D,2));q=(C*dr).reshape(N,3,2).sum(2);qp=(LCp*dr+C*Lp+cr).reshape(N,3,2).sum(2)
   gq=(Jc*dr[:,:,None]+C[:,:,None]*J).reshape(N,3,2,6).sum(2)
   cr2=2*np.einsum('nij,nj,j->ni',gq,2*x,np.repeat(D,2))
   p1.append(qp);pR.append(qp*xr[:,None]+q*LRp[:,None]+cr2)
  ACT.append(np.c_[np.concatenate(p1,1),np.concatenate(pR,1),lpodd])
 p0=oriented_evaluate(Y,P,cam,ps);aa=oriented_evaluate(Y,B,cam,ps)-p0
 return p0,aa,np.stack(Q,1),np.stack(T,1),np.stack(ACT,1)
def apply_trial(Y,B,P,cam,ps,globalpass,globalact,co,cg):
 p,aa,Lp,Lt,act=project_terms(Y,B,P,cam,ps,globalpass,globalact)
 return p-np.einsum('nki,ki->nk',Lp,co),aa-np.einsum('nki,ki->nk',Lt-Lp,co),np.einsum('nki,ki->nk',act,cg)
def main():
 t0=time.process_time();old=json.load(open(PARENT/'R5_SIGNED_NEUTRAL_RESIDUAL_NOMINAL.json'))['records'];coeff=json.load(open(PARENT/'matrix_lower_v1/MATRIX_LOWER_DEVELOPMENT_FROZEN.json'))['fits'];split=json.load(open(BASE/'R5_passive_split_poisson_qmc.json'))['roots']
 out=[]
 for held,seed in enumerate(ROOTS):
  co=np.asarray(coeff[held]['primal']);beta=np.asarray(coeff[held]['dual_beta']);cg=np.asarray(split[held]['cg'])
  assert np.allclose(beta,old[held]['beta'],atol=1e-10,rtol=1e-10)
  X,lw,_=proposal(M,9,seed);W=np.exp(lw-logsumexp(lw));spline,_=conditional(M,ROOTS[1-held])
  chi=[];Rchi=[];single=[];avg=[];checks={}
  for j in range(0,len(X),8):
   Y=X[j:j+8];B=drift(M,Y);P,A=decompose(M,Y,B);Ch,a,Fg,grad=dual_source(Y,P,A,spline,beta);Bw=B+grad;GP,GA,GW=fields(Y,B,P,Bw)
   chi.append(Ch);Rchi.append(a)
   ss=[];av=[]
   for c,cam in enumerate(CAM):
    S0=apply_trial(Y,B,P,cam,CAM[cam],GP,GA,co[c],cg[c]);W0=apply_trial(Y,Bw,P,cam,CAM[cam],GW,GA,co[c],cg[c])[1]
    reps,cnt=orbit(cam);A0=np.asarray([apply_trial(Y,B,P,cam,q,GP,GA,co[c],cg[c])for q in reps]);avg0=A0.mean(0)
    Aw=np.asarray([apply_trial(Y,Bw,P,cam,q,GW,GA,co[c],cg[c])[1]for q in reps]);ss.append((*S0,W0));av.append((*avg0,Aw.mean(0)))
    if j==0:
     # Cross-check against original source functions on both camera orientations
     r=eval_high(M,Y,B,P,cam);s0=project_terms(Y,B,P,cam,CAM[cam],GP,GA)
     e=[float(np.max(abs(a-b)))for a,b in zip(r,s0[:4])]
     b0=eval_basis(M,Y,B,P,cam)[4]
     e.append(float(np.max(abs(b0-s0[4]))))
     assert max(e)<1e-7,e
     checks[cam+'_original_term_errors']=e
     # Every signed permutation, including all stabilizer/conjugate copies.
     all48=[];errs=[]
     for T in G48:
      q=tuple(transf(k,T)for k in CAM[cam]);all48.append(apply_trial(Y,B,P,cam,q,GP,GA,co[c],cg[c]))
     assert np.allclose(np.mean(all48,axis=0),avg0,atol=1e-8,rtol=1e-8)
     checks[cam+'_48_minus_12_max']=float(np.max(abs(np.mean(all48,axis=0)-avg0)))
   if j==0:
    err=[]
    for T in G48:
     ix=mapping(T);p=dual_source(Y[:2,ix],P[:2,ix],A[:2,ix],spline,beta)
     err.append([np.max(abs(p[0]-Ch[:2])),np.max(abs(p[1]-a[:2])),np.max(abs(p[2]-Fg[:2]))])
    checks['dual_invariance_max']=np.max(err,axis=0).tolist();assert max(checks['dual_invariance_max'])<1e-7
   single.append(np.asarray(ss));avg.append(np.asarray(av))
  chi=np.concatenate(chi);a=np.concatenate(Rchi)
  S1=np.concatenate(single,axis=2);P1=np.concatenate(avg,axis=2)
  def summarize(z):
   b,rg,lpcontrol,weak=z.transpose(1,0,2,3);C=np.einsum('n,cnk->ck',W,rg-chi[None,:,None]*b);cv=np.einsum('n,cnk->ck',W,lpcontrol);ctrl=C-cv
   e0=np.sqrt(np.einsum('n,cnk->ck',W,b*b));ea=np.sqrt(W@(a*a));ip=np.einsum('n,n,cnk->ck',W,a,b)
   shift=ip/(4*eta);half=ea*e0/(4*eta)
   raw=np.stack([C+shift-half,C+shift+half],axis=-1);controlled=np.stack([ctrl+shift-half,ctrl+shift+half],axis=-1)
   cw=np.einsum('n,cnk->ck',W,weak);cw2=np.einsum('n,cnk->ck',W,weak*weak);c0=rg-chi[None,:,None]*b;c02=np.einsum('n,cnk->ck',W,c0*c0)
   return dict(weak_mean=cw.tolist(),weak_controlled_mean=(cw-cv).tolist(),weak_RMS=np.sqrt(cw2).tolist(),direct_RMS=np.sqrt(c02).tolist(),weak_raw_interval=np.stack([cw+shift-half,cw+shift+half],axis=-1).tolist(),weak_controlled_interval=np.stack([cw-cv+shift-half,cw-cv+shift+half],axis=-1).tolist(),primal_RMS=e0.tolist(),dual_RMS=float(ea),signed_inner_product=ip.tolist(),raw_mean=C.tolist(),zero_mean_control_quadrature=cv.tolist(),controlled_mean=ctrl.tolist(),signed_shift=shift.tolist(),signed_halfwidth=half.tolist(),raw_interval=raw.tolist(),controlled_interval=controlled.tolist(),raw_exclusion=(raw[...,0]*raw[...,1]>0).tolist(),controlled_exclusion=(controlled[...,0]*controlled[...,1]>0).tolist())
  s=summarize(S1);p=summarize(P1)
  for k,v in [('primal_RMS','primal_RMS'),('dual_RMS','conditional_dual_RMS'),('signed_inner_product','signed_inner_product'),('raw_mean','uncorrected_mean'),('controlled_mean','controlled_mean')]:
   assert np.allclose(s[k],old[held][v],atol=1e-7,rtol=1e-8),(held,k,np.max(abs(np.asarray(s[k])-old[held][v])))
  out.append(dict(held=held,mathematical_seed=seed,fixture_checks=checks,single=s,cubic_projected=p,primal_RMS_improvement=(np.asarray(s['primal_RMS'])/np.asarray(p['primal_RMS'])).tolist()))
  print('root',held,'checks',checks,'RMS B old/new',np.asarray(s['primal_RMS'])[1,[2,4,5]].tolist(),np.asarray(p['primal_RMS'])[1,[2,4,5]].tolist(),'signed projected B',np.asarray(p['controlled_interval'])[1,[2,4,5]].tolist(),flush=True)
 names=[PARENT/'R5_SIGNED_NEUTRAL_RESIDUAL_NOMINAL.json',PARENT/'matrix_lower_v1/MATRIX_LOWER_DEVELOPMENT_FROZEN.json',BASE/'R5_passive_split_poisson_qmc.json',BASE/'passive_conditional_high_dual_qmc.py',BASE/'passive_split_poisson_qmc.py',BASE/'passive_conditional_dual_shell_R5.py',BASE/'static_active_triad_hodge.py',BASE/'field_static_preflight.py']
 report=dict(scope='known passive Gibbs no physical acquisition; exact cubic projector, spline and moments nominal; unchanged source trials',group_size=48,orbit_representatives={cam:[list(q)for q in orbit(cam)[0]]for cam in CAM},multiplicity=4,R=R,r=PARAM[R][0],u=M.u,g=M.g,eta=eta,N=M.N,inputs={str(p.relative_to(BASE)):hashlib.sha256(p.read_bytes()).hexdigest()for p in names},records=out,cpu_seconds=time.process_time()-t0)
 (OUT/'R5_CUBIC_PROJECTOR_NOMINAL.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
