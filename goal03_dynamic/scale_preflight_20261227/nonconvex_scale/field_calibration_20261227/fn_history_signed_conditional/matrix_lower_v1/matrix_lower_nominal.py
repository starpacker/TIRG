import pathlib,sys,json,hashlib,time
import numpy as np
OUTDIR=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(OUTDIR.parent.parent))
from passive_conditional_high_dual_qmc import *
from passive_conditional_dual_shell_R5 import expanded
OUTDIR=pathlib.Path(__file__).resolve().parent;P=OUTDIR.parent
R=5;DEV=202612281703;M=FieldStrang(R,PARAM[R][0],0,H).model;eta=9+PARAM[R][0];K=M.K
pre=list(setup(M));ip,iq,il=pre[:3];pre[3]=pre[3]*((ip!=M.i0)&(iq!=M.i0)&(il!=M.i0))[None,:];ex=expanded(M,pre)
def make_basis(Y,G,phi):
 # Full real orthonormal Fourier gradients; complex representation sums
 # conjugate ± modes and real uniform mode, preserving real inner product.
 x=Y[:,M.i0].real;yv=Y.copy();yv[:,M.i0]=0.;v=np.sum(abs(yv)**2,axis=1)
 U=np.zeros_like(Y);U[:,M.i0]=1.
 F=[phi,phi*x[:,None]**2,phi*v[:,None]]
 deriv=[G,G*x[:,None,None]**2+2*x[:,None,None]*phi[:,:,None]*U[:,None,:],
          G*v[:,None,None]+2*phi[:,:,None]*yv[:,None,:]]
 for cam in CAM:
  ids=[M.idx[q]for q in CAM[cam]]
  zz=to_real(Y[:,ids]/S)
  for f in lowfun(cam):
   a=np.stack([np.broadcast_to(q,(len(Y),))for q in f(*zz.T)],1)
   fc=a[:,0];d=np.zeros_like(Y)
   d[:,ids]=(a[:,1:7:2]+1j*a[:,2:7:2])/(2*S)
   d[:,M.N-1-np.array(ids)]=d[:,ids].conj()
   F.append(fc[:,None]);deriv.append(d[:,None,:])
 mask0=np.zeros(len(K),bool)
 for cut in [45,90,int(K.max())]:
  mask=(K>0)&(K<=cut)&(~mask0);mask0|=mask
  if not mask.any():continue
  yy=Y*mask;v0=np.sum(abs(yy)**2,axis=1)
  for n in (1,3):
   F.append((v0*x**n)[:,None]);deriv.append((2*yy*x[:,None]**n+n*v0[:,None]*x[:,None]**(n-1)*U)[:,None,:])
 return np.concatenate(F,axis=1),np.concatenate(deriv,axis=1)
def create_data(seed):
 X,lw,m=proposal(M,9,seed);w=np.exp(lw-logsumexp(lw))
 # Existing source terms, all neutral. No actual physical data.
 prim,dual,raw=gather_high(M,X,pre)
 rows=[];E=None
 for j in range(0,len(X),4):
  Y=X[j:j+4];B=drift(M,Y);P,A=decompose(M,Y,B);aa,G=get(M,Y,ex);G=G[:,:len(ex[3]),:];G[:,:,M.i0]=0
  phi=np.einsum('nki,ni->nk',G,Y.conj()).real/3;Lp=np.einsum('nki,ni->nk',G,P.conj()).real
  trial,J=make_basis(Y,G,phi)
  e=np.einsum('n,nki,nli->kl',w[j:j+len(Y)],J,J.conj()).real
  E=e if E is None else E+e
  rows.append((phi,Lp,trial))
 E=(E+E.T)/2
 arr=[np.concatenate([r[k]for r in rows])for k in range(3)]
 print('data',seed,'ESS',1/(w@w),'basis',E.shape,flush=True)
 return dict(prim=prim,raw=raw,w=w,phi=arr[0],Lp=arr[1],trial=arr[2],E=E)
def make_source(T,spline):
 p,aa,L0,Lt=T['prim'];z=T['raw'];w=T['w']
 beta=ls(T['Lp'],z[:,1]+spline(z[:,0],1)-spline(z[:,0])*z[:,2],w)
 co=np.empty((2,len(PAIRS),L0.shape[-1]))
 for cam in range(2):
  for k in range(len(PAIRS)):co[cam,k]=ls(L0[cam,:,k],p[cam,:,k],w)
 return beta,co
def residual(T,src,spline):
 beta,co=src;p,aa,L0,Lt=T['prim'];z=T['raw'];w=T['w']
 R0=p-np.einsum('cnki,cki->cnk',L0,co);rg=aa-np.einsum('cnki,cki->cnk',Lt-L0,co)
 assert np.max(abs(z[:,0]))<=5.
 a=z[:,1]+spline(z[:,0],1)-spline(z[:,0])*z[:,2]-T['Lp']@beta
 C=np.einsum('n,cnk->ck',w,rg-(T['phi']@beta)[None,:,None]*R0)
 return np.column_stack([a,R0.transpose(1,0,2).reshape(len(a),-1)]),C
def weighted_gram(x,w,y=None):
 if y is None:y=x
 return x.T@(w[:,None]*y)
def setup_dev(T):
 E=T['E'];d=np.sqrt(np.maximum(np.diag(E),1e-20));z=E/d[:,None]/d[None,:]
 vals,V=np.linalg.eigh((z+z.T)/2);rank=vals>1e-8*vals[-1];J=(V[:,rank]/d[:,None])/np.sqrt(vals[rank])[None,:]
 assert np.max(abs(J.T@E@J-np.eye(rank.sum())))<2e-6
 return J,vals
def interval(L,U,C):
 L=(L+L.T)/2;D=(U-L+U.T-L.T)/2
 ev=np.linalg.eigvalsh(D);d=np.diag(D);ok=bool(ev.min()>=-1e-8 and np.min(d)>=-1e-10)
 center=(L[0,1:]+U[0,1:])/2;half=.5*np.sqrt(np.maximum(0.,d[0]*d[1:]))
 return dict(PSD_valid_nominal=ok,eigenvalues=ev.tolist(),mid=center.tolist(),half=half.tolist(),bounds=np.stack([C.ravel()+center-half,C.ravel()+center+half],axis=-1).reshape(2,6,2).tolist())
def main():
 t0=time.process_time()
 old=json.load(open(P/'R5_SIGNED_NEUTRAL_RESIDUAL_NOMINAL.json'))['records'];split=json.load(open(P.parent/'R5_passive_split_poisson_qmc.json'))['roots']
 # Frozen original sources rebuilt exactly from fixed old rules. The lower
 # matrix trial coefficients are fit on the independent dev rule only.
 roots=[create_data(s)for s in ROOTS];splines=[conditional(M,s)[0]for s in ROOTS]
 dev=create_data(DEV);J,eigs=setup_dev(dev);out=[]
 fits=[]
 for held in range(2):
  tr=1-held;src=make_source(roots[tr],splines[tr]);assert np.allclose(src[0],old[held]['beta'],rtol=1e-9,atol=1e-9)
  zd,cd=residual(dev,src,splines[tr]);Bd=weighted_gram(dev['trial']@J,dev['w'],zd)
  # Dev Dirichlet Gram in frozen basis is identity to rounding precision.
  Cd=np.linalg.solve(J.T@dev['E']@J,Bd);fits.append((src,Cd))
 # Persist development basis and coefficients before evaluating old rule
 # lower matrix. Full old-model beta/coefficients and exact source hashes.
 frozen=dict(scope='independent static development trial basis and lower variational coefficients',development_seed=DEV,old_seeds=ROOTS,normalization_transform=J.tolist(),normalized_energy_eigenvalues=eigs.tolist(),fits=[dict(held=h,dual_beta=s[0].tolist(),primal=s[1].tolist(),lower_coefficients=c.tolist())for h,(s,c)in enumerate(fits)])
 fp=OUTDIR/'MATRIX_LOWER_DEVELOPMENT_FROZEN.json';fp.write_text(json.dumps(frozen,indent=2)+'\n')
 seal=hashlib.sha256(fp.read_bytes()).hexdigest();print('development freeze',seal,flush=True)
 for held,(src,Cd) in enumerate(fits):
  T=roots[held];Z,C=residual(T,src,splines[1-held]);m=np.array(split[held]['passive_held']['mean']);ctrl=C-(m[...,2]-m[...,4])
  assert np.allclose(ctrl,old[held]['controlled_mean'],rtol=1e-8,atol=1e-8)
  w=T['w'];Gz=weighted_gram(Z,w);U=(Gz+Gz.T)/(4*eta);E=J.T@T['E']@J;E=(E+E.T)/2;B=weighted_gram(T['trial']@J,w,Z)
  assert np.allclose(Gz[0,1:].reshape(2,6),old[held]['signed_inner_product'],rtol=1e-8,atol=1e-8)
  LM=Cd.T@B+B.T@Cd-Cd.T@E@Cd;LM=(LM+LM.T)/2
  eo=np.linalg.eigvalsh(E);assert eo.min()>0
  opt=B.T@np.linalg.solve(E,B);opt=(opt+opt.T)/2
  u=interval(LM,U,ctrl);v=interval(opt,U,ctrl);z0=interval(np.zeros_like(U),U,ctrl)
  assert np.allclose(z0['bounds'],old[held]['controlled_nominal_interval'],rtol=1e-8,atol=1e-8)
  out.append(dict(held=held,energy_eigenvalues=eo.tolist(),gram=Gz.tolist(),U=U.tolist(),L_fixed=LM.tolist(),L_span_nominal=opt.tolist(),fixed=u,span_nominal_diagnostic=v,original=z0))
  print('held',held,'PSD fixed/opt',u['PSD_valid_nominal'],v['PSD_valid_nominal'],'old/fixed/opt B',np.asarray(z0['bounds'])[1,[2,4,5]].tolist(),np.asarray(u['bounds'])[1,[2,4,5]].tolist(),np.asarray(v['bounds'])[1,[2,4,5]].tolist(),flush=True)
 report=dict(scope='same original passive static known-Gibbs mathematical rules, new independent dev rule for Galerkin lower trial; no physical acquisitions nor true integral certificate',frozen_sha=seal,source_sha=hashlib.sha256((OUTDIR/'matrix_lower_nominal.py').read_bytes()).hexdigest(),protocol_sha=hashlib.sha256((OUTDIR/'MATRIX_LOWER_PROTOCOL.md').read_bytes()).hexdigest(),old_evidence_sha=hashlib.sha256((P/'R5_SIGNED_NEUTRAL_RESIDUAL_NOMINAL.json').read_bytes()).hexdigest(),dev_seed=DEV,results=out,cpu_seconds=time.process_time()-t0)
 (OUTDIR/'MATRIX_LOWER_NOMINAL_RESULT.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
