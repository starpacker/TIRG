"""Physically derived f·G Gaussian projection removed before invariant Krylov fit.
Static mathematical inputs; no population sign certificate."""
import mh_weak_B_physical_source_krylov as srcmod
from mh_weak_B_physical_source_krylov import *
from mh_weak_B_prep_krylov import base_maps,inner
# analytically project exact Gaussian physical f·G onto invariant Wick linear/cubic features
def base_projection():
 s=v;p0=sum(s);mf=.02*np.sum(K*s)
 A=np.bincount(iq,weights=coef*s[ip],minlength=123);B=np.sum(coef*s[ip]*s[iq])
 pol=defaultdict(float);pol[(61,)]=np.sqrt(v[61])*(mf+mf*p0/2+B)
 for i,j,k in triples:
  c=-.18*float(W[i]@W[j]);pol[key((int(i),int(j),int(k)))]+=np.sqrt(v[i]*v[j]*v[k])*(c*(Q[k]+p0/2)+mf/6+A[i])
 return np.array([inner(pol,p)/inner(p,p)for p in base_maps()])
proj0=base_projection();base_lambda=1-np.diag(Dg)/np.diag(M0)
powers=(0,8,32)
def residual(x,s=0):
 f=feat(x);return feature(x,tuple(q+s for q in powers))-f@np.stack([proj0*base_lambda**(q+s)for q in powers],axis=1)
def calibrate(root=76202,lg=10):
 Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(lg));C=np.zeros((3,3));C0=np.zeros((len(b0),3))
 for i in range(0,len(Z),16):
  x=realvec(Z[i:i+16])*np.sqrt(v)[None];r=residual(x);C+=r.T@r;C0+=feat(x).T@r
 C/=len(Z);C0/=len(Z);s,U=eigh(C);keep=s>max(s)*1e-7
 T=U[:,keep]/np.sqrt(s[keep])
 return T,dict(reference_cov_eigs=s.tolist(),dim=int(sum(keep)),base_cross_rms=float(np.linalg.norm(C0@T)))
def fit(tr,T,root=8351,lg=10):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));M=D=B=MG=DG=BG=None;sw=0.;nb=len(b0)
 for st in range(0,len(Z),16):
  x,y,w,al,tf,tr0,yg,tfg,trg=sample(Z[st:st+16])
  f=np.column_stack((feat(x),residual(x)@T));fy=np.column_stack((feat(y),residual(y)@T));fg=np.column_stack((feat(yg),residual(yg)@T))
  m,d,b=stat(len(x),f,fy,w,al,tf,tr0);mg,dg,bg=stat(len(x),f,fg,np.ones(len(x)),np.ones(len(x)),tfg,trg)
  M=m if M is None else M+m;D=d if D is None else D+d;B=b if B is None else B+b;MG=mg if MG is None else MG+mg;DG=dg if DG is None else DG+dg;BG=bg if BG is None else BG+bg;sw+=sum(w)
 n=len(Z);Mr=M/sw;Dr=D/sw;Br=B/sw
 Mc=Mr.copy();Dc=Dr.copy();Bc=Br.copy()
 # Reference old basis block exact; residual directions exactly orthogonal to the old invariant Gaussian eigenspace, so cross M,D zero.
 for A,AA,GG in ((Mc,M0,MG),(Dc,Dg,DG)):
  A[:nb,:nb]+=AA-GG[:nb,:nb]/n;A[:nb,nb:]-=GG[:nb,nb:]/n;A[nb:,:nb]-=GG[nb:,:nb]/n
 Bc[:nb]+=b0-BG[:nb]/n;Bc[nb:]-=BG[nb:]/n
 attempts=[]
 for c in (1.,.75,.5,.25,0.):
  mm=Mr+c*(Mc-Mr);dd=Dr+c*(Dc-Dr);bb=Br+c*(Bc-Br);mm=(mm+mm.T)/2;dd=(dd+dd.T)/2;sv,U=eigh(mm)
  if min(sv)<=0:attempts.append([c,float(min(sv)),None]);continue
  V=U/np.sqrt(sv);lam=eigh(V.T@dd@V,eigvals_only=True);attempts.append([c,float(min(sv)),float(min(lam)),float(max(lam))])
  if min(lam)>=-1e-8 and max(lam)<=2+1e-8:break
 assert min(lam)>=-1e-8 and max(lam)<=2+1e-8
 K0=np.eye(len(mm))-solve(mm,dd,assume_a='pos');b=solve(mm,bb,assume_a='pos');H=np.zeros((61,len(mm)))
 for i in range(60):H[i+1]=K0@H[i]+b
 return H,dict(root=root,nodes=n,control=c,attempts=attempts,condition=float(max(sv)/min(sv)),eig=[float(min(lam)),float(max(lam))])
if __name__=='__main__':
 T,cal=calibrate();print('Gaussian projection calibration',cal,flush=True)
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');H,meta=fit(tr,T);print('fit',meta,flush=True)
 # reuse exact coupled conditional audit; reference power shift gives K_G extra exactly
 srcmod.feature=lambda x,powers=(0,8,32):residual(x,int(powers[0]))@T
 # residual() references original feature symbol, not the monkey-patched srcmod namespace alias
 out=[]
 for root in (8751,8752):
  r=srcmod.audit(tr,H,np.ones(T.shape[1]),root,lg=8);out.append(r);print(root,'old/new',r['sum_Jensen_L2'],r['sum_positive_cross'],'trial change',r['trial_change_L2'],flush=True)
  (HERE/'MH_WEAK_B_PHYSICAL_SOURCE_WICK_PROJECTED.json').write_text(json.dumps(dict(scope='actual original Gibbs mathematical static conditional residual development; exact Gaussian orthogonal projection of physical f·G, no population certificate',calibration=cal,fit=meta,runs=out),default=lambda x:x.tolist(),indent=2)+'\n')
