"""Source-targeted invariant degree-five enrichment of actual startup h_n.
Static mathematical Gaussian pair integration; no physical acquisitions / population certificate."""
from mh_weak_B_prep_krylov import *
def make(tr):
 base=base_maps();hc=tr['hcontrolled'];bc=solve(tr['h_M'],tr['h_b'],assume_a='pos')
 radials=[{(61,61):v[61]},defaultdict(float),defaultdict(float)]
 for k in range(123):
  if k!=61:radials[1][key((k,122-k))]+=v[k]
  if K[k]>=45:radials[2][key((k,122-k))]+=v[k]
 candidates=[]
 for rr in (hc,bc):
  P=defaultdict(float)
  for c,p in zip(rr,base):
   for t,d in p.items():P[t]+=c*d
  for rad in radials:
   Qp=defaultdict(float)
   for t,c in P.items():
    for k,d in rad.items():
     for s,mul in wickprod(t,k).items():Qp[s]+=c*d*mul
   candidates.append(Qp)
 E=[]
 for c in candidates:
  for p in base+E:
   q=inner(c,p)/inner(p,p)
   for t,k in p.items():c[t]-=q*k
  n=math.sqrt(inner(c,c))
  if n>1e-9:E.append({t:q/n for t,q in c.items()if abs(q)>1e-18})
 extraD=np.zeros((len(E),len(E)))
 for i,p in enumerate(E):
  for j,q in enumerate(E):
   extraD[i,j]=sum(c*q.get(t,0.)*norm(t)*(1-np.prod(D0[list(t)]))for t,c in p.items())
 return E,extraD
def fit(tr,E,ep,Gextra,root=76201,lg=10):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));M=D=B=MG=DG=BG=None;sw=0.
 for st in range(0,len(Z),8):
  x,y,w,al,tf,tr0,yg,tfg,trg=sample(Z[st:st+8])
  f=extfeat(x,ep);fy=extfeat(y,ep);fg=extfeat(yg,ep)
  m,d,b=stat(len(x),f,fy,w,al,tf,tr0);mg,dg,bg=stat(len(x),f,fg,np.ones(len(x)),np.ones(len(x)),tfg,trg)
  M=m if M is None else M+m;D=d if D is None else D+d;B=b if B is None else B+b;MG=mg if MG is None else MG+mg;DG=dg if DG is None else DG+dg;BG=bg if BG is None else BG+bg;sw+=sum(w)
 ne=len(E);n=len(Z);nb=len(b0);Mr=np.zeros((nb+ne,nb+ne));Dr=Mr.copy();Mr[:nb,:nb]=M0;Dr[:nb,:nb]=Dg;Mr[nb:,nb:]=np.eye(ne);Dr[nb:,nb:]=Gextra
 Br=np.r_[b0,np.zeros(ne)];Mc=M/sw-MG/n+Mr;Dc=D/sw-DG/n+Dr;Bc=B/sw-BG/n+Br
 attempts=[]
 for c in (1.,.75,.5,.25,0.):
  mm=(1-c)*M/sw+c*Mc;dd=(1-c)*D/sw+c*Dc;bb=(1-c)*B/sw+c*Bc;mm=(mm+mm.T)/2;dd=(dd+dd.T)/2;sv,U=eigh(mm)
  if min(sv)<=0:attempts.append([c,float(min(sv)),None]);continue
  V=U/np.sqrt(sv);lam=eigh(V.T@dd@V,eigvals_only=True);attempts.append([c,float(min(sv)),float(min(lam))])
  if min(lam)>=-1e-8 and max(lam)<=2+1e-8:break
 assert min(lam)>=-1e-8 and max(lam)<=2+1e-8
 K0=np.eye(nb+ne)-solve(mm,dd,assume_a='pos');b=solve(mm,bb,assume_a='pos');H=np.zeros((61,nb+ne))
 for i in range(60):H[i+1]=K0@H[i]+b
 return H,dict(root=root,nodes=n,control=c,attempts=attempts,eig=[float(min(lam)),float(max(lam))])
def audit(tr,H,ep,kp,root,lg=9):
 nbase=len(b0);M,D,b=[tr[k]for k in('h_M','h_D','h_b')];K0=np.eye(nbase)-solve(M,D,assume_a='pos');b=solve(M,b,assume_a='pos');old=np.zeros((61,nbase))
 for i in range(60):old[i+1]=K0@old[i]+b
 Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg));sw=0.;stat0=np.zeros((2,60,3));diff=0.
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w)
  z=x/np.sqrt(v)[None];zm=m/np.sqrt(v)[None];f0=feat(x);ex=ev(z,ep);kg=ev(z,kp);F=np.column_stack((f0,ex));R=[[],[]]
  for j in range(2):
   eta=realvec(zz[:,123*(j+1):123*(j+2)]);pairs=[];ke=kg.copy()
   for sig in (1,-1):
    y=m+sig*math.sqrt(2*h)*eta;yg=D0[None]*x+sig*np.sqrt(sig2)[None]*eta;cc=cond(x,G,f,U,y);pairs.append(cc)
    ke+=.5*(cc[1][:,None]*(ev(cc[0],ep)-ex)-(ev(yg/np.sqrt(v)[None],ep)-ex))
   c=eval_cond(z,zm,Sinv,pairs);kb=c[0][1].real;src=-.5*sum(b for yy,al,ind,d,t,r,dJ,b,ch in pairs);Kext=np.column_stack((kb,ke))
   R[0].append(kb@old[:60].T-f0@old[1:].T+src[:,None]);R[1].append(Kext@H[:60].T-F@H[1:].T+src[:,None])
  for i in range(2):
   r1,r2=R[i];stat0[i]+=np.einsum('n,nij->ij',w,np.stack((.5*(r1**2+r2**2),.5*(r1**4+r2**4),r1*r2),axis=-1))
  diff+=w@((F@H[[48,52,56,60]].mean(0)-f0@old[[48,52,56,60]].mean(0))**2)
 ss=stat0/sw
 return dict(root=root,nodes=len(Z),residual_display=ss,sum_Jensen_L2=np.sqrt(ss[:,:,0]).sum(1),sum_positive_cross=np.sqrt(np.maximum(0,ss[:,:,2])).sum(1),trial_change_L2=math.sqrt(diff/sw))
if __name__=='__main__':
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');E,G=make(tr);ep=pack(E);kp=pack(E,True);H,meta=fit(tr,E,ep,G);print('fit',len(E),meta,flush=True);out=[]
 for root in (8751,8752):
  r=audit(tr,H,ep,kp,root);out.append(r);print(root,'old/new',r['sum_Jensen_L2'],r['sum_positive_cross'],'trial change',r['trial_change_L2'],flush=True)
  (HERE/'MH_WEAK_B_PREPARED_SOURCE_ENRICH.json').write_text(json.dumps(dict(scope='actual static conditional startup Galerkin residual development; no population certificate',extra_dim=len(E),fit=meta,runs=out),default=lambda x:x.tolist(),indent=2)+'\n')
