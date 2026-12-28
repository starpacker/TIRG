"""Known passive static math, finite y-only Gaussian inverse trial, no data acquisitions."""
from pathlib import Path
import sys,json,hashlib,time,itertools,math
import numpy as np
from scipy.special import roots_jacobi
OUT=Path(__file__).resolve().parent;sys.path.insert(0,str(OUT.parent/'a_w_gaussian_v1'));sys.path.insert(0,str(OUT.parent/'cubic_projection_v1'));sys.path.insert(0,str(OUT.parent.parent))
from gaussian_chaos_nominal import coeff_matrix,modes,keys,pos,inv,var,mass
from cubic_projection_nominal import orbit,oriented_evaluate,dual_source,M,eta,ex,pre
from passive_conditional_high_dual_qmc import proposal,conditional,ROOTS,logsumexp,drift,decompose,CAM,PAIRS
OUT=Path(__file__).resolve().parent;BASE=OUT.parent.parent
R=5;u=M.u;r=float(M.rs[0]);lam=M.K+mass;neg=np.arange(M.N-1,-1,-1);zero=M.i0
assert np.all(M.keys[neg]==-M.keys)
# Complete sparse p=q+l; all q,l high, p may 0.
ip,iq,il=pre[:3];ok=(iq!=zero)&(il!=zero);ip,iq,il=[x[ok]for x in (ip,iq,il)]
pstarts=np.r_[0,np.flatnonzero(np.diff(ip))+1];pids=ip[pstarts];assert len(pids)==M.N
orderq=np.argsort(iq,kind='stable');qsorted=iq[orderq];qstarts=np.r_[0,np.flatnonzero(np.diff(qsorted))+1];qids=qsorted[qstarts];assert len(qids)==M.N-1
qh,lh=np.array([inv[k]for k in iq]),np.array([inv[k]for k in il])
hp=ip!=zero;pp,qq,ll=ip[hp],iq[hp],il[hp];hpstarts=np.r_[0,np.flatnonzero(np.diff(pp))+1];hpids=pp[hpstarts];assert len(hpids)==M.N-1
hi,hj,hk=np.array([inv[k]for k in neg[pp]]),np.array([inv[k]for k in qq]),np.array([inv[k]for k in ll])
def quadrature():
 beta=5*mass/9-1;ks=np.arange(126);truth=1/(9*ks+5*mass);audit=[]
 for n in (8,12,16,20,24,32):
  x,w=roots_jacobi(n,0,beta);s=(x+1)/2;w0=w/(9*2**(beta+1));approx=s[None,:]**ks[:,None]@w0;err=float(np.max(abs(approx/truth-1)));audit.append((n,err))
  if err<=1e-6:return -np.log(s)/9,w0/s**(5*mass/9),audit
 raise ValueError('quadrature bound preflight')
def full(y):
 z=y.copy();z[:,zero]=0.;return z
def dot(a,b):return np.einsum('ni,ni->n',a,b.conj()).real
def grad3(z,coef):
 G=np.zeros_like(z);G[:,hpids]=3*np.add.reduceat(z[:,qq]*z[:,ll]*coef[None,:],hpstarts,axis=1)
 return dot(G,z)/3,G
def trace5(c,s):
 # coefficient on ordered high neutral triple; all symmetry exact.
 S=s.sum()
 negidx=np.array([modes[tuple(-k)]for k in keys]);T0=np.sum(s*c[np.arange(len(s)),negidx]);cs=c@s
 return (T0+2*(cs[hi]+cs[hj]+cs[hk])+S*(c[hi,hj]+c[hj,hk]+c[hk,hi]))/10
def prep(beta,w):
 c=coeff_matrix(beta);coef=c[qh,lh];wavg=w[0]+w[1]/mass+3*w[2]/mass**2
 q3=(c[hi,hj]*(M.K[ll]+r+u/(2*mass))+c[hj,hk]*(M.K[pp]+r+u/(2*mass))+c[hk,hi]*(M.K[qq]+r+u/(2*mass)))/3-u*wavg/6
 h3=q3+(5*u/3)*trace5(c,var);k3=-h3/(lam[pp]+lam[qq]+lam[ll])
 ts,weights,qa=quadrature();quad=[]
 for t,wt in zip(ts,weights):
  e=np.exp(-lam*t);st=var*e[pos]**2;std=-2*lam[pos]*st
  quad.append((e,float(wt),trace5(c,st),trace5(c,std)))
 return coef,h3,k3,quad,qa
def K5(z,coef):
 # C Fourier convolution; all q,l high, p incl0.
 C=np.zeros_like(z);C[:,pids]=np.add.reduceat(z[:,iq]*z[:,il]*coef[None,:],pstarts,axis=1)
 F=M.field(z);Y3=M.modes(F**3);val=dot(C,Y3)
 # derivative w.r.t complex Fourier amplitudes, conjugated into real frame.
 Dq=2*np.add.reduceat((z[:,il]*Y3[:,ip].conj()*coef[None,:])[:,orderq],qstarts,axis=1)
 G=np.zeros_like(z);G[:,qids]=Dq.conj()
 G+=3*M.modes(M.field(C)*F*F);G[:,zero]=0.
 return val,G
def trial(y,prepared):
 coef,h3,k3,quad,qa=prepared;v3,g3=grad3(y,k3);LG3,_=grad3(y,h3)
 val=v3.copy();grad=g3.copy();LG=LG3.copy()
 for e,wt,tr,trdot in quad:
  z=y*e;Kv,Kg=K5(z,coef);tv,tg=grad3(z,tr);td,_=grad3(z,trdot)
  W=Kv-10*tv;Gw=Kg-10*tg;dW=dot(Gw,-lam*z)-10*td
  scale=-u*wt/6;val+=scale*W;grad+=scale*Gw*e;LG+=scale*dW
 return [(v3,g3,LG3),(val,grad,LG)]
def semigroup_W(y,coef,t,c):
 e=np.exp(-lam*t);z=y*e;st=var*e[pos]**2
 Kv,Kg=K5(z,coef);tv,tg=grad3(z,trace5(c,st));td,_=grad3(z,trace5(c,-2*lam[pos]*st))
 return Kv-10*tv,dot(Kg-10*tg,-lam*z)-10*td
def checks(beta,w,prepared):
 # deterministic nonphysical test states and high real directions.
 q=np.arange(M.N)-zero;Y=(.002*np.cos(q*.27)+.003j*np.sin(q*.19))[None,:];Y=full(Y);Z=(.01*np.cos(q*.13)+.02j*np.sin(q*.11))[None,:];Z=full(Z)
 coef,_,_,_,qa=prepared;eps=1e-6
 a0=trial(Y,prepared);ap=trial(Y+eps*Z,prepared);am=trial(Y-eps*Z,prepared)
 ge=[float(np.max(abs((p[0]-m[0])/(2*eps)-dot(a[1],Z))))for a,p,m in zip(a0,ap,am)]
 c=coeff_matrix(beta);t=.012;fd=(semigroup_W(Y,coef,t+eps,c)[0]-semigroup_W(Y,coef,t-eps,c)[0])/(2*eps)
 de=float(np.max(abs(fd-semigroup_W(Y,coef,t,c)[1])))
 assert max(ge+[de])<1e-7,(ge,de)
 # L_G full finite-difference trace on small directions is expensive; analytic
 # semigroup derivative tested above, cubic exact rate denominator.
 return dict(trial_gradient_FD=ge,semigroup_derivative_FD=de,quadrature_relative_inverse_errors=qa)
def main():
 start=time.process_time();old=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_DUAL_SHELL.json'))['roots'];wc=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_BBAR_CONTROL.json'))['roots'];out=[]
 for held,seed in enumerate(ROOTS):
  beta=np.asarray(old[held]['beta']);w=np.asarray(next(z['w_coeff']for z in wc if z['held']==held and z['config']=='energy'and z['reg']==.0001));prepared=prep(beta,w);ck=checks(beta,w,prepared)
  X,lw,_=proposal(M,9,seed);W=np.exp(lw-logsumexp(lw));spline,_=conditional(M,ROOTS[1-held])
  a=[];aw=[];bp=[];rg=[];C0=[];res=[[],[]];wres=[[],[]];corrD=[[],[]];corrW=[[],[]];psis=[[],[]];lgerr=[[],[]]
  for j in range(0,len(X),8):
   Y=X[j:j+8];y=full(Y);B=drift(M,Y);P,A=decompose(M,Y,B);Ch,rc,Fg,gradchi=dual_source(Y,P,A,spline,beta)
   x=Y[:,zero].real;wx=w[0]+w[1]*x*x+w[2]*x**4;wp=2*w[1]*x+4*w[2]*x**3
   Rw=-dot(A+gradchi,P)+wx*P[:,zero].real+wp
   bb=[];rr=[];cw=[]
   for cam in CAM:
    ps=orbit(cam)[0]
    bb.append(np.mean([oriented_evaluate(Y,P,cam,p)for p in ps],axis=0))
    rr.append(np.mean([oriented_evaluate(Y,B,cam,p)-oriented_evaluate(Y,P,cam,p)for p in ps],axis=0))
   bb=np.asarray(bb);rr=np.asarray(rr);bp.append(bb);rg.append(rr);a.append(rc);aw.append(Rw)
   driftcorr=full(P+lam*Y)
   for k,(psi,gr,lg) in enumerate(trial(y,prepared)):
    LP=lg+dot(gr,driftcorr);res[k].append(rc-LP);wres[k].append(Rw-LP);psis[k].append(psi)
    corrD[k].append(-psi[None,:,None]*bb)
    weak=[]
    for cam in CAM:
     weak.append(np.mean([oriented_evaluate(Y,P+gr,cam,p)-oriented_evaluate(Y,P,cam,p)for p in orbit(cam)[0]],axis=0))
    corrW[k].append(np.asarray(weak))
   if j%128==0:print('root',held,'block',j,'checks',ck if j==0 else '',flush=True)
  a=np.concatenate(a);aw=np.concatenate(aw);b=np.concatenate(bp,axis=1);rg0=np.concatenate(rg,axis=1)
  # original C integrand recomputed on all nodes using frozen χhat, no new controls.
  Ch=[]
  for j in range(0,len(X),8):
   Y=X[j:j+8];B=drift(M,Y);P,A=decompose(M,Y,B);Ch.append(dual_source(Y,P,A,spline,beta)[0])
  C=np.einsum('n,cnk->ck',W,rg0-np.concatenate(Ch)[None,:,None]*b)
  bn=np.sqrt(np.einsum('n,cnk->ck',W,b*b));summaries=[]
  for name, aa,ww,cd,cw in [('old',a,aw,None,None)]+[(('cubic_only','cubic_quintic')[k],np.concatenate(res[k]),np.concatenate(wres[k]),np.concatenate(corrD[k],axis=1),np.concatenate(corrW[k],axis=1))for k in range(2)]:
   rm=float(np.sqrt(W@(aa*aa)));rw=float(np.sqrt(W@(ww*ww)));ip=np.einsum('n,n,cnk->ck',W,aa,b);shift=ip/(4*eta);half=rm*bn/(4*eta)
   if cd is None:d=np.zeros_like(C);v=np.zeros_like(C);rd=rv=np.zeros_like(C)
   else:
    d=np.einsum('n,cnk->ck',W,cd);v=np.einsum('n,cnk->ck',W,cw);rd=np.sqrt(np.einsum('n,cnk->ck',W,cd*cd));rv=np.sqrt(np.einsum('n,cnk->ck',W,cw*cw))
   D=C+d;V=C+v
   z=dict(trial=name,source_Rchi_RMS=rm,source_Rw_RMS=rw,correction_direct=d.tolist(),correction_weak=v.tolist(),correction_direct_RMS=rd.tolist(),correction_weak_RMS=rv.tolist(),signed_inner=ip.tolist(),halfwidth=half.tolist(),direct_nominal=np.stack([D+shift-half,D+shift+half],-1).tolist(),weak_correction_nominal=np.stack([V+shift-half,V+shift+half],-1).tolist())
   summaries.append(z);print('root',held,name,'RMS Rchi/Rw',rm,rw,'B direct / weak',np.asarray(z['direct_nominal'])[1,[2,4,5]].tolist(),np.asarray(z['weak_correction_nominal'])[1,[2,4,5]].tolist(),flush=True)
  assert abs(summaries[0]['source_Rchi_RMS']-old[held]['new'])<1e-8
  out.append(dict(held=held,seed=seed,checks=ck,primal_simple_RMS=bn.tolist(),original_raw_C=C.tolist(),records=summaries))
 report=dict(scope='pure known passive static mathematics; finite y-only extra trial, original moments and conditionals nominal; no physics purchases',R=R,roots=out,source_hashes={str(p.relative_to(BASE)):hashlib.sha256(p.read_bytes()).hexdigest()for p in (BASE/'R5_PASSIVE_CONDITIONAL_DUAL_SHELL.json',BASE/'R5_PASSIVE_CONDITIONAL_BBAR_CONTROL.json',OUT.parent/'a_w_gaussian_v1/gaussian_chaos_nominal.py',OUT.parent/'cubic_projection_v1/cubic_projection_nominal.py')},cpu_seconds=time.process_time()-start)
 (OUT/'R5_POISSON_TRIAL_NOMINAL.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
