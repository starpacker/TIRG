"""Exact Gaussian conditional Wick expectation of physical f·G (degree 3+5).
Use as invariant source Krylov enrichment of original MH h_n, static math cubature.
"""
from mh_weak_B_prepared_source_enrich import *
# ordered quadratic force pairs
pairs0=[(p,q,ix[tuple(W[p]+W[q])])for p in range(123)for q in range(123)if tuple(W[p]+W[q])in ix]
ip,iq,ik=np.array(pairs0).T;coef=-.18*np.einsum('ij,ij->i',W[ip],W[iq])
def wick_expect(m,s):
 # m physical Fourier coefficients, s symmetric conditional Gaussian spectrum
 G,f,_,_=model(m);p0=np.sum(s);mf=.02*np.sum(K*s)
 A=np.bincount(iq,weights=coef*s[ip],minlength=123);B=np.sum(coef*s[ip]*s[iq]);m2=proj(field(m)**2)
 # cubic cross-contraction with q leg and pair s+t=-q, real real-field inner product
 cross=np.sum((A[None]*m*m2.conj()).real,axis=1)
 base=np.sum((f.conj()*G).real,axis=1)+mf*G[:,61].real+p0/2*np.sum((f.conj()*m).real,axis=1)+cross+(mf*p0/2+B)*m[:,61].real
 return base
def feature(x,powers=(0,8,32)):
 cols=[]
 for s in powers:
  lam=D0**s;m=x*lam[None];cov=v*(1-lam*lam)
  cols.append(wick_expect(m,cov))
 return np.column_stack(cols)
def deterministic_check():
 # Independent numerical check of Wick formula against the actual force and quartic drift
 x=realvec(np.sin(np.arange(123)*.199)[None])*np.sqrt(v)[None]
 mu=x*D0[None]**8;sv=v*(1-D0**16)
 z=ndtri(qmc.Sobol(123,scramble=True,seed=90231).random_base2(12));vals=[]
 for i in range(0,len(z),32):
  Y=mu+realvec(z[i:i+32])*np.sqrt(sv)[None];G,f,_,_=model(Y);vals.extend(np.sum((f.conj()*G).real,axis=1))
 true=wick_expect(mu,sv)[0]
 # exact q=s=0 checks original function.
 G,f,_,_=model(x);err=float(abs(wick_expect(x,np.zeros(123))[0]-np.sum((f.conj()*G).real)))
 assert err<1e-10
 return dict(zero_cov_error=err,formula=float(true),mathematical_cubature=float(np.mean(vals)),math_standard_error_display=float(np.std(vals)/np.sqrt(len(vals))))
def ext(x,scale,shift=None):
 return np.column_stack((feat(x),feature(x, (0,8,32)if shift is None else(1,9,33))/scale))
def fit(tr,root=76202,lg=10):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));M=D=B=MG=DG=BG=None;sw=0.;scale=np.array([3.,3.,3.])
 for st in range(0,len(Z),16):
  x,y,w,al,tf,tr0,yg,tfg,trg=sample(Z[st:st+16]);f=ext(x,scale);fy=ext(y,scale);fg=ext(yg,scale)
  m,d,b=stat(len(x),f,fy,w,al,tf,tr0);mg,dg,bg=stat(len(x),f,fg,np.ones(len(x)),np.ones(len(x)),tfg,trg)
  M=m if M is None else M+m;D=d if D is None else D+d;B=b if B is None else B+b;MG=mg if MG is None else MG+mg;DG=dg if DG is None else DG+dg;BG=bg if BG is None else BG+bg;sw+=sum(w)
 nb=len(b0);n=len(Z)
 # Exact Gaussian control on the old base only; appended source Krylov entries keep actual raw integrals.
 Mc=M/sw;Dc=D/sw;Bc=B/sw
 dM=np.zeros_like(Mc);dD=np.zeros_like(Dc);dB=np.zeros_like(Bc)
 dM[:nb,:nb]=M0-MG[:nb,:nb]/n;dD[:nb,:nb]=Dg-DG[:nb,:nb]/n;dB[:nb]=b0-BG[:nb]/n
 attempts=[]
 for c in (1.,.75,.5,.25,0.):
  mm=Mc+c*dM;dd=Dc+c*dD;bb=Bc+c*dB;mm=(mm+mm.T)/2;dd=(dd+dd.T)/2;sv,U=eigh(mm)
  if min(sv)<=0:attempts.append([c,float(min(sv)),None]);continue
  V=U/np.sqrt(sv);lam=eigh(V.T@dd@V,eigvals_only=True);attempts.append([c,float(min(sv)),float(min(lam)),float(max(lam))])
  if min(lam)>=-1e-8 and max(lam)<=2+1e-8:break
 assert min(lam)>=-1e-8 and max(lam)<=2+1e-8
 K0=np.eye(len(mm))-solve(mm,dd,assume_a='pos');b=solve(mm,bb,assume_a='pos');H=np.zeros((61,len(mm)))
 for i in range(60):H[i+1]=K0@H[i]+b
 return H,scale,dict(root=root,nodes=n,control=c,attempts=attempts,condition=float(max(sv)/min(sv)),eig=[float(min(lam)),float(max(lam))])
def audit(tr,H,scale,root,lg=8):
 nbase=len(b0);M,D,b=[tr[k]for k in('h_M','h_D','h_b')];K0=np.eye(nbase)-solve(M,D,assume_a='pos');b=solve(M,b,assume_a='pos');old=np.zeros((61,nbase))
 for i in range(60):old[i+1]=K0@old[i]+b
 Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg));sw=0.;stat0=np.zeros((2,60,3));diff=0.
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w)
  z=x/np.sqrt(v)[None];zm=m/np.sqrt(v)[None];f0=feat(x);ex=feature(x)/scale;kg=feature(x,(1,9,33))/scale;F=np.column_stack((f0,ex));R=[[],[]]
  for j in range(2):
   eta=realvec(zz[:,123*(j+1):123*(j+2)]);pairs=[];ke=kg.copy()
   for sig in (1,-1):
    y=m+sig*math.sqrt(2*h)*eta;yg=D0[None]*x+sig*np.sqrt(sig2)[None]*eta;cc=cond(x,G,f,U,y);pairs.append(cc)
    ke+=.5*(cc[1][:,None]*(feature(y)/scale-ex)-(feature(yg)/scale-ex))
   c=eval_cond(z,zm,Sinv,pairs);kb=c[0][1].real;src=-.5*sum(b for yy,al,ind,d,t,r,dJ,b,ch in pairs);Kext=np.column_stack((kb,ke))
   R[0].append(kb@old[:60].T-f0@old[1:].T+src[:,None]);R[1].append(Kext@H[:60].T-F@H[1:].T+src[:,None])
  for i in range(2):
   r1,r2=R[i];stat0[i]+=np.einsum('n,nij->ij',w,np.stack((.5*(r1**2+r2**2),.5*(r1**4+r2**4),r1*r2),axis=-1))
  diff+=w@((F@H[[48,52,56,60]].mean(0)-f0@old[[48,52,56,60]].mean(0))**2)
 ss=stat0/sw
 return dict(root=root,nodes=len(Z),residual_display=ss,sum_Jensen_L2=np.sqrt(ss[:,:,0]).sum(1),sum_positive_cross=np.sqrt(np.maximum(0,ss[:,:,2])).sum(1),trial_change_L2=math.sqrt(diff/sw))
if __name__=='__main__':
 check=deterministic_check();print('Wick check',check,flush=True)
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');H,scale,meta=fit(tr);print('fit',meta,flush=True);out=[]
 for root in (8751,8752):
  r=audit(tr,H,scale,root);out.append(r);print(root,'old/new',r['sum_Jensen_L2'],r['sum_positive_cross'],'trial change',r['trial_change_L2'],flush=True)
  (HERE/'MH_WEAK_B_PHYSICAL_SOURCE_KRYLOV.json').write_text(json.dumps(dict(scope='exact physical Wick source formula; mathematical static conditional residual development, not population certificate',Wick_check=check,fit=meta,runs=out),default=lambda x:x.tolist(),indent=2)+'\n')
