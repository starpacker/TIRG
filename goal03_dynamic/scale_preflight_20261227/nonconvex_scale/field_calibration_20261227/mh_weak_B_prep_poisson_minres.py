"""Fit actual conditional Poisson residual, ridge around exact Gaussian inverse.
Frozen trial F. Training/validation/audit all mathematical Gaussian inputs."""
from mh_weak_B_prep_poisson_galerkin import *
def inverse_coeff(F,E):
 psi={t:c/(1-np.prod(D0[list(t)]))for t,c in F.items()}
 maps=base_maps()+E
 co=np.array([inner(psi,p)/inner(p,p)for p in maps])
 d=defaultdict(float,psi)
 for a,b in zip(co,maps):
  for t,v in b.items():d[t]-=a*v
 err=gnorm(d);assert err<1e-10,err
 return co,err
def collect(ep,kp,ef,root,lg):
 Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg));sw=0.;RR=[];Fs=[];Ws=[]
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);z=x/np.sqrt(v)[None];zm=m/np.sqrt(v)[None];f0=feat(x);extra=ev(z,ep);kg=ev(z,kp);Fext=np.column_stack((f0,extra));F=Fext@ef;RR0=[]
  for j in range(2):
   eta=realvec(zz[:,123*(j+1):123*(j+2)]);pairs=[];ke=kg.copy()
   for sig in (1,-1):
    y=m+sig*math.sqrt(2*h)*eta;yg=D0[None]*x+sig*np.sqrt(sig2)[None]*eta;cc=cond(x,G,f,U,y);pairs.append(cc);ey=ev(cc[0],ep);eg=ev(yg/np.sqrt(v)[None],ep);ke+=.5*(cc[1][:,None]*(ey-extra)-(eg-extra))
   cs=eval_cond(z,zm,Sinv,pairs);Kbase=cs[0][1].real;Kext=np.column_stack((Kbase,ke));RR0.append(Kext-Fext)
  RR.append(np.stack(RR0,axis=0));Fs.append(F);Ws.append(w)
 R=np.concatenate(RR,axis=1);ff=np.concatenate(Fs);ww=np.concatenate(Ws);return R,ff,ww/ww.sum()
def score(data,co):
 R,F,w=data;a=F+R[0]@co;b=F+R[1]@co
 return dict(cross=float(w@(a*b)),jensen=float(w@(.5*(a*a+b*b))),signed=float(w@(.5*(a+b))))
def main():
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');F,E,ef,Gextra=extra_poisson(tr);ep=pack(E);kp=pack(E,True);co,err=inverse_coeff(F,E);print('exact psi inverse',err,flush=True)
 train=collect(ep,kp,ef,65201,11);val=collect(ep,kp,ef,65202,9);R,F,w=train
 cross=.5*(R[0].T@(w[:,None]*R[1])+R[1].T@(w[:,None]*R[0]));mean=.5*(R[0]+R[1]);g=mean.T@(w*F)
 # Ridge in exact Gaussian mass around reference solution.
 Mr=np.zeros_like(cross);Mr[:len(b0),:len(b0)]=M0;Mr[len(b0):,len(b0):]=np.eye(len(E))
 sv,U=eigh(Mr);V=U/np.sqrt(sv);H=(V.T@cross@V+V.T@cross.T@V)/2;h1=V.T@(cross@co+g)
 # reject indefinite candidates rather than silently clip
 candidates=[('Gaussian inverse',co,score(train,co),score(val,co))]
 for lam in [1.,.1,.01,.003,.001,.0003,.0001,.00003,.00001,.000003,.000001]:
  M=H+lam*np.eye(len(H))
  if min(eigh(M,eigvals_only=True))<=0:continue
  c=co-V@solve(M,h1,assume_a='pos');candidates.append((lam,c,score(train,c),score(val,c)))
 # Validation selection by cross with nonnegative Jensen secondary; keep control if invalid.
 viable=[r for r in candidates if r[3]['cross']>=0];best=min(viable,key=lambda r:(r[3]['cross'],r[3]['jensen']))
 print('validation',[(r[0],r[2],r[3])for r in candidates],'chosen',best[0],flush=True)
 out=[]
 for root in (65211,65212):
  audit=collect(ep,kp,ef,root,9);r=dict(root=root,reference=score(audit,co),chosen=score(audit,best[1]));out.append(r);print(r,flush=True)
 np.savez_compressed(HERE/'MH_WEAK_B_PREP_POISSON_MINRES_TRIAL.npz',reference=co,psi=best[1],ef=ef)
 (HERE/'MH_WEAK_B_PREP_POISSON_MINRES.json').write_text(json.dumps(dict(scope='mathematical fit/validation/independent residual audit only',basis=len(ef),inverse_error=err,chosen=best[0],candidates=[dict(lam=r[0],train=r[2],valid=r[3])for r in candidates],audit=out),indent=2)+'\n')
if __name__=='__main__':main()
