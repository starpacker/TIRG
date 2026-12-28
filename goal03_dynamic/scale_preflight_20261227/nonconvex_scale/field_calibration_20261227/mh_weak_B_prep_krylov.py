"""Full-orbit preparation test as exact extra degree-five Krylov basis.
Actual passive MH static Gaussian quadrature; no physical trajectories or population error certificate.
"""
from mh_weak_B_prep_full_orbit import *
import mh_weak_B_preparation_dual as prepmod
# use invariant charged polynomial features from old cubic basis
Sinv=prepmod.Sinv
def base_maps():
 return [{(61,):1.}]+[{t:n/len(groups[ke])for t,n in Counter(map(key,groups[ke])).items()}for ke in keys]
def inner(poly,q):return sum(c*q.get(t,0.)*norm(t)for t,c in poly.items())
def extra_maps(tr,ss=(0,4,16,32)):
 F=polynomial_F(tr,True);ref=base_maps()
 bc=np.array([inner(F,p)/inner(p,p)for p in ref]);perp=defaultdict(float,F)
 for c,p in zip(bc,ref):
  for t,d in p.items():perp[t]-=c*d
 perp={t:c for t,c in perp.items()if abs(c)>1e-22}
 ts=list(perp);cs=np.array([perp[t]for t in ts]);nn=np.array([norm(t)for t in ts]);la=np.array([np.prod(D0[list(t)])for t in ts])
 P=np.array([la**s for s in ss]).T;G=P.T@((cs*cs*nn)[:,None]*P)
 orth=[]
 for i in range(len(ss)):
  b=np.eye(len(ss))[i]
  for u in orth:b-=u*(u@G@b)
  n0=math.sqrt(max(0,b@G@b))
  if n0>math.sqrt(G[0,0])*1e-6:orth.append(b/n0)
 Qm=np.array(orth).T;C=cs[:,None]*(P@Qm)
 assert np.max(abs(C.T@(nn[:,None]*C)-np.eye(C.shape[1])))<1e-7
 E=[{t:c for t,c in zip(ts,C[:,j])if abs(c)>1e-20}for j in range(C.shape[1])]
 Gextra=C.T@((nn*(1-la))[:,None]*C)
 ef=np.r_[bc,np.sqrt(G[0,0]),np.zeros(len(E)-1)]
 return F,E,np.array(ef),Gextra,dict(gaussian_perp_L2=math.sqrt(G[0,0]),krylov_dim=len(E),gaussian_F_L2=gnorm(F))
def pack(E,KG=False):
 out=defaultdict(lambda:np.zeros(len(E)))
 for j,p in enumerate(E):
  for t,c in p.items():
   if KG:c*=np.prod(D0[list(t)])
   for k,n in unwick(t).items():out[k][j]+=c*n
 pre=[]
 for d in (1,3,5):
  ts=[t for t,c in out.items()if len(t)==d and np.max(np.abs(c))>1e-20]
  pre.append((np.array(ts,dtype=int).reshape(-1,d),np.array([out[t]for t in ts]).reshape(-1,len(E))))
 return pre
def ev(z,pre):
 out=np.zeros((len(z),pre[0][1].shape[1]),complex)
 for t,c in pre:
  if len(t):
   tmp=np.ones((len(z),len(t)),complex)
   for j in range(t.shape[1]):tmp*=z[:,t[:,j]]
   out+=tmp@c
 return out.real
def extfeat(x,Epack):
 z=x/np.sqrt(v)[None];return np.column_stack((feat(x),ev(z,Epack)))
def fit(tr,Epack,KGpack,ef,Gextra,root=78201,lg=10):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));M=D=MG=DG=None;sw=0.
 for st in range(0,len(Z),8):
  x,y,w,alpha,r,yg,rg=sample_forR(Z[st:st+8])
  f=extfeat(x,Epack);fy=extfeat(y,Epack);fg=extfeat(yg,Epack)
  m,d=cov(f,fy,w,w*alpha/2);mg,dg=cov(f,fg,np.ones(len(x)),np.ones(len(x))/2)
  M=m if M is None else M+m;D=d if D is None else D+d;MG=mg if MG is None else MG+mg;DG=dg if DG is None else DG+dg;sw+=sum(w)
 ne=len(ef)-len(b0);n=len(Z);Mr=np.zeros((len(ef),len(ef)));Dr=Mr.copy();Mr[:len(b0),:len(b0)]=M0;Dr[:len(b0),:len(b0)]=Dg;Mr[len(b0):,len(b0):]=np.eye(ne);Dr[len(b0):,len(b0):]=Gextra
 Mc=M/sw-MG/n+Mr;Dc=D/sw-DG/n+Dr
 # check empirical Galerkin is a contraction; don't silently repair numerical matrix
 attempts=[]
 for c in (1.,.75,.5,.25,0.):
  mm=(1-c)*M/sw+c*Mc;dd=(1-c)*D/sw+c*Dc;mm=(mm+mm.T)/2;dd=(dd+dd.T)/2;sv,U=eigh(mm)
  if min(sv)<=0:
   attempts.append([c,float(min(sv)),None,None]);continue
  V=U/np.sqrt(sv);lam,E=eigh(V.T@dd@V);attempts.append([c,float(min(sv)),float(min(lam)),float(max(lam))])
  if min(lam)>=-1e-8 and max(lam)<=2+1e-8:break
 assert min(lam)>=-1e-8 and max(lam)<=2+1e-8
 Ke=np.eye(len(ef))-solve(mm,dd,assume_a='pos')
 # fixed original h trial (50 basis), new exact terminal dual F in augmented basis.
 H=np.zeros((61,len(b0)));M0h,D0h,b0h=[tr[k]for k in ('h_M','h_D','h_b')];Kh=np.eye(len(b0))-solve(M0h,D0h,assume_a='pos');bh=solve(M0h,b0h,assume_a='pos')
 for j in range(60):H[j+1]=Kh@H[j]+bh
 T=np.zeros((61,len(ef)));wt=np.zeros(60);wt[[47,51,55,59]]=.25
 for j in range(59,-1,-1):T[j]=Ke@T[j+1]+wt[j]*ef
 return H,T,wt,dict(lambda_min=float(min(lam)),lambda_max=float(max(lam)),mass_condition=float(max(sv)/min(sv)),control_fraction=c,control_attempts=attempts,root=root,nodes=n)
def audit(tr,prep,Epack,KGpack,ef,root,lg=9):
 H,T,wt,meta=prep;Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg))
 sw=0.;statH=np.zeros((60,3));statT=np.zeros((60,3));signed=np.zeros(60);Fnorm=0.
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w)
  z=x/np.sqrt(v)[None];zm=m/np.sqrt(v)[None]
  f0=feat(x);extra=ev(z,Epack);kg=ev(z,KGpack);Fext=np.column_stack((f0,extra));Ftest=Fext@ef;Fnorm+=w@(Ftest**2)
  R=[];Q=[]
  for j in range(2):
   eta=realvec(zz[:,123*(j+1):123*(j+2)]);pairs=[];kp=kg.copy()
   for sig in (1,-1):
    y=m+sig*math.sqrt(2*h)*eta;yg=D0[None]*x+sig*np.sqrt(sig2)[None]*eta
    # same actual conditional OU-Stein base kernel estimator and J1 source
    cc=cond(x,G,f,U,y);pairs.append(cc)
    ey=ev(cc[0],Epack);eg=ev(yg/np.sqrt(v)[None],Epack)
    kp+=.5*(cc[1][:,None]*(ey-extra)-(eg-extra))
   cs=eval_cond(z,zm,Sinv,pairs)
   Kbase=cs[0][1].real;source=-.5*sum(b for yy,al,ind,d,t,r,dJ,b,ch in pairs)
   R.append(Kbase@H[:60].T-f0@H[1:].T+source[:,None])
   Kext=np.column_stack((Kbase,kp));Q.append(Kext@T[1:].T-Fext@T[:60].T+Ftest[:,None]*wt[None])
  R1,R2=R;Q1,Q2=Q;dd=Fext@T[:60].T
  statH+=np.einsum('n,nij->ij',w,np.stack((.5*(R1**2+R2**2),.5*(R1**4+R2**4),R1*R2),axis=-1))
  statT+=np.einsum('n,nij->ij',w,np.stack((.5*(Q1**2+Q2**2),.5*(Q1**4+Q2**4),Q1*Q2),axis=-1))
  signed+=np.sum(w[:,None]*.5*(R1+R2)*dd,axis=0)
 e=np.sqrt(statH[:,0]/sw);q=np.sqrt(statT[:,0]/sw);price=e@np.cumsum(q[::-1])[::-1]
 return dict(root=root,nodes=len(Z),F_L2=math.sqrt(Fnorm/sw),forward_error=statH/sw,dual_error=statT/sw,signed=signed/sw,signed_total=float(sum(signed)/sw),product_display=float(price))
if __name__=='__main__':
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');F,E,ef,Gextra,meta=extra_maps(tr)
 ep=pack(E);kp=pack(E,True);print(meta,'coeff F',ef[-len(E):],flush=True)
 # fixed polynomial check against old exact full orbit expansion at deterministic mathematical states
 Z=np.sin(np.arange(4*123).reshape(4,123)*.314);x=realvec(Z)*np.sqrt(v)[None]
 ff=np.column_stack((feat(x),ev(x/np.sqrt(v)[None],ep)))@ef
 exact=eval_poly(x/np.sqrt(v)[None],prepare_poly(F));err=np.max(abs(ff-exact));assert err<1e-10
 pr=fit(tr,ep,kp,ef,Gextra);print('fit',pr[3],'F exact',err,flush=True)
 np.savez_compressed(HERE/'MH_WEAK_B_PREP_KRYLOV_TRIAL.npz',H=pr[0],T=pr[1],wt=pr[2],ef=ef)
 out=[]
 for root in (8751,8752):
  res=audit(tr,pr,ep,kp,ef,root);out.append(res);print(root,'signed',res['signed_total'],'product',res['product_display'],flush=True)
  (HERE/'MH_WEAK_B_PREP_KRYLOV.json').write_text(json.dumps(dict(scope='mathematical static prep dual audit on exact full-orbit Krylov trial; not a population certificate',basis=meta,fit=pr[3],F_rep_error=float(err),runs=out),default=lambda x:x.tolist(),indent=2)+'\n')
