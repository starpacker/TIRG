"""High Wick normal form plus actual low linear relaxation coefficient.
Two-root crossfit on same static archive; no physics or confirmation acquisition.
"""
from static_wick_high_corrector import prep,evaluate,sha,HERE
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,drift
from static_active_hodge_projection import make_grad
from static_hodge_energy_control_variate import lap,prepare
from static_phase_skew_control_variate import fit
import numpy as np,json
def batch(M,X,pr,pre):
 b=drift(M,X);Y=M.field(X);sq=M.modes(Y*Y);cube=M.modes(Y**3)
 G,_=make_grad(M,X,Y,sq,cube);LF=np.einsum('san,sn->sa',G.conj(),b).real+lap(M,X,pre)
 a,c,la,lc,F2,F3=evaluate(X,b,pr);eta=a+c;Le=la+lc;F=F2+F3
 lam=pr['cfg'][:,2];h=X[:,pr['ip'],None];Lh=b[:,pr['ip'],None];low=Lh-F;comm=Le-lam*eta+F
 Gam=np.einsum('sn,ni,nj->sij',abs(X)**2,M.keys,M.keys);pen=np.linalg.inv(Gam)[:,0,0]
 return dict(LF=LF,h=h,Lh=Lh,eta=eta,Le=Le,low=low,comm=comm,pen=pen)
def concat(xs):return {k:np.concatenate([v[k] for v in xs])for k in xs[0]}
def gamma(train):
 h=train['h'];Lh=train['Lh'];low=train['low']
 d=np.mean(abs(h)**2,axis=0)
 return -np.mean((h.conj()*Lh).real,axis=0)/d,-np.mean((h.conj()*low).real,axis=0)/d
def observ(data,pr,g0,g1):
 lam=pr['cfg'][:,2];h=data['h'];Lh=data['Lh'];eta=data['eta'];Le=data['Le'];low=data['low'];comm=data['comm'];pen=data['pen'][:,None]
 w=1/((lam+pen)*lam*NOISE[9])
 q=NOISE[9]
 c0=lam/(lam+g0);c1=lam/(lam+g1)
 u0=c0*h;Lu0=c0*Lh;v=c1*(h+eta);Lv=c1*(Lh+Le)
 r0=c0*(Lh+g0*h);lo=c1*(low+g1*h);co=c1*comm;r=lo+co
 assert np.max(abs(r-(lam*h-lam*v+Lv)))<1e-8
 Q0=(abs(h-u0)**2-(u0.conj()*Lu0).real/lam)/q
 Q1=(abs(h-v)**2-(v.conj()*Lv).real/lam)/q
 # The linear-only comparator uses the same directly fitted mass/relaxation coefficient.
 return np.stack([np.broadcast_to(abs(h)**2/q,Q1.shape),Q0,Q1,abs(r0)**2*w,abs(lo)**2*w,abs(co)**2*w,2*(lo.conj()*co).real*w,abs(r)**2*w,abs(c1*eta)**2/q,-(v.conj()*Lv).real/(lam*q),np.broadcast_to(g0,Q1.shape),np.broadcast_to(g1,Q1.shape)],axis=-1)
def bounds(arr):
 out=np.full(arr.shape[:-1]+(2,2),np.nan)
 for j,(a,b)in enumerate([(1,3),(2,7)]):
  q=arr[...,a];r=arr[...,b];good=(q>=0)&(r>=0)
  out[...,j,0][good]=np.maximum(0,np.sqrt(q[good])-np.sqrt(r[good]))**2
  out[...,j,1][good]=(np.sqrt(q[good])+np.sqrt(r[good]))**2
 return out
def clean(x):
 if isinstance(x,list):return [clean(v)for v in x]
 if isinstance(x,float)and not np.isfinite(x):return None
 return x
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pr=prep(M);pre=prepare(M);roots=[];shas=[]
 for seed in SEEDS[R]:
  p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(p)==rec['sha256'];shas.append(rec['sha256']);arr=np.load(p)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):chains.append(concat([batch(M,arr[l,j:j+8,c,:],pr,pre)for j in range(0,arr.shape[1],8)]))
   levels.append(chains)
  roots.append(levels)
 def calc(skip=None):
  out=[]
  for lev in range(2):
   data=[[v for c,v in enumerate(roots[r][lev])if (r,c)!=skip]for r in range(2)]
   vals=[]
   for rr in range(2):
    tr=concat(data[1-rr]);te=concat(data[rr]);g0,g1=gamma(tr);assert min(g0.min(),g1.min())>0
    a=observ(tr,pr,g0,g1);b=observ(te,pr,g0,g1)
    w=fit(tr['LF'],a.reshape(len(a),-1));cv=(b.reshape(len(b),-1)-te['LF']@w).reshape(b.shape)
    vals.append(np.stack([b.mean(0),cv.mean(0)]))
   out.append(vals)
  return np.array(out)
 point=calc();jk=np.array([calc((r,c))for r in range(2)for c in range(N)]);avg=point.mean(1);jm=jk.mean(2);se=np.sqrt((len(jk)-1)/len(jk)*((jm-jm.mean(0))**2).sum(0))
 out=dict(scope='actual Wick high normal form plus crossfit low linear relaxation; existing static data only; plug-in not certified',R=R,kappa=M.kap,raw_sha256=shas,configs=pr['cfg'].tolist(),axes=['level','held_root','raw/controlled','config','columns'],columns=['white_h_norm2','Q_linear','Q_normal','linear_resid','centered_low_resid','commutator_resid','low_comm_cross','normal_resid','scaled_eta_norm2','normal_energy_over_lambda','linear_gamma','low_gamma'],root_points=point.tolist(),root_mean=avg.tolist(),chain_refit_jackknife_SE=se.tolist(),complex_half_M2_envelope=clean(bounds(avg).tolist()))
 (HERE/f'R{R}_static_wick_renormalized_corrector.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
 print(R,'fine centered normal',avg[1,1][:,[1,2,3,4,5,6,7,8,10,11]].tolist(),'M2half',bounds(avg)[1,1].tolist(),flush=True)
if __name__=='__main__':
 for R in PARAM:run(R)
