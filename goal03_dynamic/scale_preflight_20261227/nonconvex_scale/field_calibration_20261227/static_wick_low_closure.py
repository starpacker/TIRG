"""Explicit low nonlinear basis with/without high Wick correction, existing static archive."""
from static_wick_high_corrector import prep,evaluate,sha,HERE
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,drift
from static_active_hodge_projection import make_grad
from static_hodge_energy_control_variate import lap,prepare
from static_phase_skew_control_variate import fit
from static_camera_time_modulus import candidate
import numpy as np,json
def batch(M,X,pr,pre):
 b=drift(M,X);Y=M.field(X);sq=M.modes(Y*Y);cube=M.modes(Y**3)
 G,_=make_grad(M,X,Y,sq,cube);LF=np.einsum('san,sn->sa',G.conj(),b).real+lap(M,X,pre)
 a,c,la,lc,_,_=evaluate(X,b,pr);eta=a+c;Le=la+lc
 cut=18*M.kap**2;K=M.K;ip=pr['ip'];h=X[:,ip];Lh=b[:,ip]
 i,j,I,J,Kk=[pr[z]for z in ('i','j','I','J','K')]
 low2=(K[i]<cut)&(K[j]<cut);low3=(K[I]<cut)&(K[J]<cut)&(K[Kk]<cut)
 i=i[low2];j=j[low2];I=I[low3];J=J[low3];Kk=Kk[low3]
 f=[h];l=[Lh]
 pair=X[:,i]*X[:,j];d2=2*b[:,i]*X[:,j]
 for wt in (np.ones(len(i)),-9*np.sum(M.keys[i]*M.keys[j],axis=1)):
  f.append(pair@wt);l.append(d2@wt)
 C=1/(K+M.m[0]);nlo=(K<cut).sum();ctr=3*np.sum(C[K<cut])
 f.append(np.sum(X[:,I]*X[:,J]*X[:,Kk],1)-ctr*h)
 l.append(3*np.sum(b[:,I]*X[:,J]*X[:,Kk],1)+6*nlo*h-ctr*Lh)
 x0=X[:,M.i0].real;b0=b[:,M.i0].real
 f.extend([h*x0,h*x0*x0]);l.extend([Lh*x0+h*b0,Lh*x0*x0+2*h*x0*b0+2*h])
 for lo,hi in [(0,9),(9,18),(18,cut)]:
  mask=(K>=lo)&(K<hi)&(K<cut)
  E=.5*np.sum(abs(X[:,mask])**2,axis=1);LE=np.sum((X[:,mask].conj()*b[:,mask]).real,axis=1)+mask.sum()
  f.append(h*E);l.append(Lh*E+h*LE+2*h*int(mask[ip]))
 fs=np.stack(f,1);ls=np.stack(l,1)
 Gam=np.einsum('sn,ni,nj->sij',abs(X)**2,M.keys,M.keys);pen=np.linalg.inv(Gam)[:,0,0]
 return dict(LF=LF,f=fs,lf=ls,eta=eta[:,2:4],Le=Le[:,2:4],pen=pen)
def concat(xs):return {k:np.concatenate([v[k]for v in xs])for k in xs[0]}
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pr=prep(M);pre=prepare(M);roots=[];shas=[]
 for seed in SEEDS[R]:
  p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rec['sha256'];shas.append(rec['sha256']);arr=np.load(p)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):chains.append(concat([batch(M,arr[l,j:j+8,c,:],pr,pre)for j in range(0,arr.shape[1],8)]))
   levels.append(chains)
  roots.append(levels)
 lams=pr['cfg'][2:4,2];scale=np.sqrt(NOISE[9])
 def calc(skip=None):
  out=[]
  for lev in range(2):
   d=[[v for c,v in enumerate(roots[r][lev])if (r,c)!=skip]for r in range(2)]
   vals=[]
   for rr in range(2):
    train=concat(d[1-rr]);test=concat(d[rr]);rows=[]
    for i,lam in enumerate(lams):
     vars=[]
     for variant in [0,1]:
      f,lf=train['f'],train['lf'];g,lg=test['f'],test['lf']
      if variant:
       f=np.column_stack([f,train['eta'][:,i]]);lf=np.column_stack([lf,train['Le'][:,i]])
       g=np.column_stack([g,test['eta'][:,i]]);lg=np.column_stack([lg,test['Le'][:,i]])
      h=f[:,0]/scale;hh=g[:,0]/scale;wt=1/(lam+train['pen']);we=1/(lam+test['pen'])
      c=candidate(f,lf,h,wt,lam)
      def obs(F,L,H,w):
       u=F@c;lu=L@c;r=lam*H-(lam*u-lu)
       return np.column_stack([abs(H-u)**2-(u.conj()*lu).real/lam,abs(r)**2*w/lam,abs(H-u)**2,-(u.conj()*lu).real/lam,abs(H)**2])
      a=obs(f,lf,h,wt);b=obs(g,lg,hh,we);co=fit(train['LF'],a);cv=b-test['LF']@co
      vars.append(np.stack([b.mean(0),cv.mean(0)]))
     rows.append(vars)
    vals.append(rows)
   out.append(vals)
  return np.array(out)
 p=calc();jk=np.array([calc((r,c))for r in range(2)for c in range(N)]);avg=p.mean(1);jm=jk.mean(2);se=np.sqrt((len(jk)-1)/len(jk)*((jm-jm.mean(0))**2).sum(0))
 def bounds(a):
  Q=a[...,0];z=a[...,1];good=(Q>=0)&(z>=0);out=np.full(Q.shape+(2,),np.nan);out[...,0][good]=np.maximum(0,np.sqrt(Q[good])-np.sqrt(z[good]))**2;out[...,1][good]=(np.sqrt(Q[good])+np.sqrt(z[good]))**2;return out
 def clean(x):
  if isinstance(x,list):return [clean(v)for v in x]
  if isinstance(x,float)and not np.isfinite(x):return None
  return x
 out=dict(scope='actual lower nonlinear polynomial closure with and without exact high Wick corrector; independent roots, same static archive; not cert',R=R,kappa=M.kap,raw_sha256=shas,lambdas_engineering=lams.tolist(),cutoff_physical=18,axes=['level','held_root','lambda','low-only/low+high','raw/controlled','columns'],columns=['Q','residual','target_difference','dirichlet_over_lambda','white_norm2'],root_points=p.tolist(),root_mean=avg.tolist(),chain_refit_jackknife_SE=se.tolist(),complex_half_M2_envelope=clean(bounds(avg).tolist()))
 (HERE/f'R{R}_static_wick_low_closure.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine controlled',avg[1,:,:,1,:].tolist(),'bounds',bounds(avg)[1,:,:,1].tolist(),flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
