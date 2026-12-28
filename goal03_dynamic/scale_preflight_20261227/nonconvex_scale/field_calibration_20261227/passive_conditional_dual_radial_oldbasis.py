"""Independent static development: symmetry invariant high-only cubic shell controls.
R5 even passive calibrated Gibbs, no physical acquisition, no confirmation.
Frozen dev node fit, evaluate same two old math rules. Generator formula exact.
"""
from passive_conditional_high_dual_qmc import *
from itertools import combinations_with_replacement
from passive_conditional_dual_shell_R5 import expanded
from scipy.linalg import solve
DEV=(202612281704,202612281705)
CUTS=[18,45,81,135,180,225]
def calc(M,X,cuts=CUTS):
 masks=[];lo=0
 for hi in cuts:
  mask=(M.K>lo)&(M.K<=hi);lo=hi
  if mask.any():masks.append(mask)
 masks=np.asarray(masks);nt=len(masks);t=list(combinations_with_replacement(range(nt),3))
 rows=[];ps=[];ls=[];raw=[]
 pre=list(setup(M));ip,iq,il=pre[:3];pre[3]=pre[3]*((ip!=M.i0)&(iq!=M.i0)&(il!=M.i0))[None,:];ex=expanded(M,pre)
 for j in range(0,len(X),8):
  Y=X[j:j+8];B=drift(M,Y);P,A=decompose(M,Y,B)
  F=M.field(Y[None]*masks[:,None]);FP=M.field(P[None]*masks[:,None])
  n=len(Y);F=F.reshape(nt,n,-1);FP=FP.reshape(nt,n,-1)
  v=[];q=[]
  # cube full spatial integral exact because Fourier grid dealiased.
  for a,b,c in t:
   v.append(np.mean(F[a]*F[b]*F[c],axis=1))
   q.append(np.mean(FP[a]*F[b]*F[c]+F[a]*FP[b]*F[c]+F[a]*F[b]*FP[c],axis=1))
  v=np.array(v).T;q=np.array(q).T
  E=np.sum(abs(Y[:,M.K>0])**2,axis=1);LE=2*np.sum((Y[:,M.K>0].conj()*P[:,M.K>0]).real,axis=1)+2*np.sum(M.K>0)
  EK=np.sum(M.K*abs(Y)**2,axis=1);LEK=2*np.sum(M.K*(Y.conj()*P).real,axis=1)+2*np.sum(M.K)
  # Euler identity cross for energy × cubic, radial weighted by per shell
  e0=float(np.sum(1/(M.K[M.K>0]+M.m[0])));ek0=float(np.sum(M.K[M.K>0]/(M.K[M.K>0]+M.m[0])))
  v2=v*(E[:,None]-e0);q2=q*(E[:,None]-e0)+v*LE[:,None]+12*v
  # For K-weighted radial energy, exact cross uses shell-split weighted coordinate, not coarse shell average.
  FK=M.field((Y*M.K)[None]*masks[:,None]).reshape(nt,n,-1)
  G=[]
  for a,b,c in t:
   G.append(np.mean(FK[a]*F[b]*F[c]+F[a]*FK[b]*F[c]+F[a]*F[b]*FK[c],axis=1))
  q3=q*(EK[:,None]-ek0)+v*LEK[:,None]+4*np.array(G).T
  v3=v*(EK[:,None]-ek0)
  # retain all original seven × three radial-shell controls; append optional products.
  old=[];oldL=[];oldG=[]
  for ii in range(0,len(Y),4):
   _,GG=get(M,Y[ii:ii+4],ex);G=GG[:,:len(ex[3]),:];G[:,:,M.i0]=0.
   old.append(np.einsum('nki,ni->nk',G,Y[ii:ii+4].conj()).real/3)
   oldL.append(np.einsum('nki,ni->nk',G,P[ii:ii+4].conj()).real)
   oldG.append(4*np.einsum('nki,ni->nk',G,(Y[ii:ii+4]*M.K).conj()).real)
  ov=np.concatenate(old);oq=np.concatenate(oldL);og=np.concatenate(oldG)
  ov2=ov*(E[:,None]-e0);oq2=oq*(E[:,None]-e0)+ov*LE[:,None]+12*ov
  ov3=ov*(EK[:,None]-ek0);oq3=oq*(EK[:,None]-ek0)+ov*LEK[:,None]+og
  ps.append(np.column_stack((ov,ov2,ov3,v,v2,v3)));ls.append(np.column_stack((oq,oq2,oq3,q,q2,q3)))
  raw.append(np.c_[Y[:,M.i0].real,-np.einsum('ni,ni->n',A,P.conj()).real,-P[:,M.i0].real])
 return np.concatenate(ps),np.concatenate(ls),np.concatenate(raw),t
def fit(X,y,w,reg):
 sd=np.sqrt(w@(X*X));keep=sd>1e-14;Z=X[:,keep]/sd[keep];M=Z.T@(w[:,None]*Z);c=np.zeros(len(sd));c[keep]=solve(M+reg*np.eye(len(M)),Z.T@(w*y),assume_a='pos')/sd[keep];return c,keep
def main():
 R=5;M=FieldStrang(R,PARAM[R][0],0,H).model;dev=[]
 for seed in DEV:
  X,lw,_=proposal(M,9,seed);w=np.exp(lw-logsumexp(lw));s,meta=conditional(M,seed);P,L,z,names=calc(M,X)
  y=z[:,1]+s(z[:,0],1)-s(z[:,0])*z[:,2]
  dev.append((P,L,z,w,y,s));print('development',seed,P.shape,flush=True)
 # Fixed config beforehand: retain cubic and radial total-energy expansion, not tune on old roots.
 # all 3 configurations retain negatives; use separate dev chosen regularization based on dev residual only.
 fitlist=[]
 for cfg,stop in (('old',21),('old_E',42),('old_E_EK',63),('old_plus_coarse',63+len(names)),('all',63+3*len(names))):
  for reg in (1e-5,1e-4,1e-3,1e-2):
   _,L,z,w,y,_=dev[0];_,Lh,zh,wh,yh,_=dev[1]
   co,keep=fit(L[:,:stop],y,w,reg);r=yh-Lh[:,:stop]@co
   fitlist.append(dict(config=cfg,columns=stop,reg=reg,coef=co.tolist(),dev_validation_rms=float(np.sqrt(wh@(r*r))),rank_display=int(keep.sum())))
 # pick only dev validated min, then freeze once.
 best=min(fitlist,key=lambda z:z['dev_validation_rms']);print('frozen',best['config'],best['reg'],best['dev_validation_rms'],flush=True)
 old=[]
 for j,seed in enumerate(ROOTS):
  X,lw,_=proposal(M,9,seed);w=np.exp(lw-logsumexp(lw));P,L,z,_=calc(M,X)
  # Use separately developed conditional spline 2 (fixed before old eval), cross-check old opposite spline.
  s=dev[1][-1];y=z[:,1]+s(z[:,0],1)-s(z[:,0])*z[:,2]
  old_s,_=conditional(M,ROOTS[1-j]);yo=z[:,1]+old_s(z[:,0],1)-old_s(z[:,0])*z[:,2]
  co=np.asarray(best['coef']);r=y-L[:,:best['columns']]@co;ro=yo-L[:,:best['columns']]@co
  val=dict(held=j,seed=seed,dual_RMS_development_spline=float(np.sqrt(w@(r*r))),dual_RMS_old_opposite_spline=float(np.sqrt(w@(ro*ro))),conditional_old_vs_dev=float(np.sqrt(w@((yo-y)**2))),mean=float(w@r));old.append(val);print(val,flush=True)
  np.savez_compressed(HERE/f'R5_RADIAL_OLD_DUAL_STATIC_ROOT{j}.npz',residual_dev=r,residual_old=ro,z0=z[:,0],weights=w,chi=P[:,:best['columns']]@co)
 out=dict(scope='known Gibbs static mathematical dev fit only, no physical acquisition, nominal residual integration not strict',R=R,cuts=CUTS,triples=[list(t)for t in names],dev=DEV,configs=fitlist,frozen=best,old_roots=old)
 (HERE/'R5_PASSIVE_CONDITIONAL_DUAL_RADIAL_OLDBASIS.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
