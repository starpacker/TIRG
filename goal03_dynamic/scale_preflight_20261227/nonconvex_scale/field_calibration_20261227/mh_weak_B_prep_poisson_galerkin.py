"""Actual K Galerkin Poisson trial for frozen full-orbit F, with exact injection.
Numerical static inputs only; no population certificate."""
from mh_weak_B_prep_krylov import *
def extra_poisson(tr):
 F=polynomial_F(tr,True);ref=base_maps()
 bc=np.array([inner(F,p)/inner(p,p)for p in ref]);perp=defaultdict(float,F)
 for c,p in zip(bc,ref):
  for t,d in p.items():perp[t]-=c*d
 perp={t:c for t,c in perp.items()if abs(c)>1e-22};ts=list(perp);cs=np.array([perp[t]for t in ts]);nn=np.array([norm(t)for t in ts]);la=np.array([np.prod(D0[list(t)])for t in ts])
 # Exact injection F, inverse of 1-K_G, second inverse and finite horizon.
 P=np.array([np.ones_like(la),1/(1-la),la**16/(1-la),la**32/(1-la),1/(1-la)**2]).T
 G=P.T@((cs*cs*nn)[:,None]*P);orth=[]
 for i in range(P.shape[1]):
  b=np.eye(P.shape[1])[i]
  for u in orth:b-=u*(u@G@b)
  n0=math.sqrt(max(0,b@G@b))
  if n0>math.sqrt(G[0,0])*1e-6:orth.append(b/n0)
 Qm=np.array(orth).T;C=cs[:,None]*(P@Qm);assert np.max(abs(C.T@(nn[:,None]*C)-np.eye(C.shape[1])))<1e-7
 E=[{t:c for t,c in zip(ts,C[:,j])if abs(c)>1e-20}for j in range(C.shape[1])]
 Gextra=C.T@((nn*(1-la))[:,None]*C);ef=np.r_[bc,np.sqrt(G[0,0]),np.zeros(len(E)-1)]
 return F,E,np.array(ef),Gextra
def fitp(ep,kp,ef,Gextra,root=65151,lg=10):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));M=D=MG=DG=None;sw=0.
 for st in range(0,len(Z),8):
  x,y,w,alpha,r,yg,rg=sample_forR(Z[st:st+8]);f=extfeat(x,ep);fy=extfeat(y,ep);fg=extfeat(yg,ep)
  m,d=cov(f,fy,w,w*alpha/2);mg,dg=cov(f,fg,np.ones(len(x)),np.ones(len(x))/2)
  M=m if M is None else M+m;D=d if D is None else D+d;MG=mg if MG is None else MG+mg;DG=dg if DG is None else DG+dg;sw+=sum(w)
 n=len(Z);ne=len(ef)-len(b0);Mr=np.zeros((len(ef),len(ef)));Dr=Mr.copy();Mr[:len(b0),:len(b0)]=M0;Dr[:len(b0),:len(b0)]=Dg;Mr[len(b0):,len(b0):]=np.eye(ne);Dr[len(b0):,len(b0):]=Gextra
 Mc=M/sw-MG/n+Mr;Dc=D/sw-DG/n+Dr
 attempts=[]
 for c in (1.,.75,.5,.25,0.):
  mm=(1-c)*M/sw+c*Mc;dd=(1-c)*D/sw+c*Dc;mm=(mm+mm.T)/2;dd=(dd+dd.T)/2;sv,U=eigh(mm)
  if min(sv)<=0:
   attempts.append([c,float(min(sv)),None,None]);continue
  V=U/np.sqrt(sv);lam,E=eigh(V.T@dd@V);attempts.append([c,float(min(sv)),float(min(lam)),float(max(lam))])
  if min(lam)>1e-8 and max(lam)<=2+1e-8:break
 assert min(lam)>1e-8 and max(lam)<=2+1e-8
 Ke=np.eye(len(ef))-solve(mm,dd,assume_a='pos');psi=solve(dd,mm@ef,assume_a='pos')
 Qs=np.array([np.linalg.matrix_power(Ke,n)@psi for n in (48,52,56,60)])
 term=psi-Qs.mean(0)
 return Ke,psi,term,dict(root=root,n=len(Z),spectrum=attempts,accepted_control=c)
def auditp(ep,kp,ef,trial,root,lg=9):
 Ke,psi,term,meta=trial;Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg));sw=0.;acc=[]
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);z=x/np.sqrt(v)[None];zm=m/np.sqrt(v)[None];f0=feat(x);extra=ev(z,ep);kg=ev(z,kp);Fext=np.column_stack((f0,extra));test=Fext@ef;p0=Fext@psi;t0=Fext@term
  inp=[]
  for j in range(2):
   eta=realvec(zz[:,123*(j+1):123*(j+2)]);pairs=[];ke=kg.copy();di=[]
   for sig in (1,-1):
    y=m+sig*math.sqrt(2*h)*eta;yg=D0[None]*x+sig*np.sqrt(sig2)[None]*eta;cc=cond(x,G,f,U,y);pairs.append(cc);ey=ev(cc[0],ep);eg=ev(yg/np.sqrt(v)[None],ep)
    ke+=.5*(cc[1][:,None]*(ey-extra)-(eg-extra))
    ye=np.column_stack((feat(y),ey));py=ye@psi;ty=ye@term;alpha=cc[1];tf=.5*np.sum((f.conj()*(y-x+h*G)).real,axis=1)
    di.append(np.column_stack((.5*alpha*(py-p0)**2,alpha*tf*(ty-t0),.5*alpha*(ty-t0)**2)))
   cs=eval_cond(z,zm,Sinv,pairs);Kbase=cs[0][1].real;Kext=np.column_stack((Kbase,ke));res=test-p0+Kext@psi
   # terminal target error from substituted Galerkin K only on its subspace
   errk=(Kext-Fext@Ke)@psi
   inp.append(np.column_stack((res,errk,(di[0]+di[1])/2)))
  v1,v2=inp;acc.append(w[:,None]*np.column_stack((test**2,p0**2,t0**2,v1[:,0]*v2[:,0],.5*(v1[:,0]**2+v2[:,0]**2),v1[:,1]*v2[:,1],.5*(v1[:,2:]+v2[:,2:]))));sw+=sum(w)
 r=np.concatenate(acc).sum(0)/sw
 out=dict(root=root,n=len(Z),F_L2=math.sqrt(r[0]),psi_L2=math.sqrt(r[1]),terminal_L2=math.sqrt(r[2]),residual_cross_square=r[3],residual_cross_L2=math.sqrt(max(0,r[3])),residual_jensen_L2=math.sqrt(r[4]),dirichlet=r[6],signed_source_terminal=r[7],terminal_dirichlet=r[8])
 print(out,flush=True);return out
if __name__=='__main__':
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');F,E,ef,Gextra=extra_poisson(tr);ep=pack(E);kp=pack(E,True)
 trial=fitp(ep,kp,ef,Gextra);print('fit',trial[3],flush=True);rows=[auditp(ep,kp,ef,trial,r)for r in (65101,65102)]
 np.savez_compressed(HERE/'MH_WEAK_B_PREP_POISSON_GALERKIN_TRIAL.npz',Ke=trial[0],psi=trial[1],term=trial[2],ef=ef)
 (HERE/'MH_WEAK_B_PREP_POISSON_GALERKIN.json').write_text(json.dumps(dict(scope='actual K Galerkin Poisson trial, mathematical static diagnostic only, not a true prep certificate',fit=trial[3],rows=rows),indent=2)+'\n')
