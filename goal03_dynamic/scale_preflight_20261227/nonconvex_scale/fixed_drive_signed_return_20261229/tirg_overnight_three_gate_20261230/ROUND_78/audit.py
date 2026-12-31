"""Static common-noise control on same six unordered independently calibrated R3-5 archives.
No raw chronology restored: static reference receives original archive permutation only.
No nonlinear integration, R6, time-odd observable or confirmation."""
from pathlib import Path
import itertools,sys,json,hashlib
import numpy as np
from scipy.signal import lfilter
from scipy.fft import irfftn,rfftn,next_fast_len
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('tirg_r75_calibrated_static_raw')
seeds={3:[1131,1132],4:[1141,1142],5:[1151,1152]}
params={3:(1.4523611275675177,-2.2997887474011196),4:(-0.0783919686473071,-4.119815818836193),5:(-1.9815948315247183,-7.704731877169397)}
hashes={1131:'a4e2b7d086bbd4aed8ac493e49009e73f7b3defc57c7a83c294b3176b8782bea',1132:'a8fe051b44a4b8766bc6dd4acaa65a8cc78b9275d6064ea99b01076e6da0d617',1141:'57e03820aa18f73e1d827ceda632a1fa8168676b6c362bb2c3270b9bc7eec731',1142:'d1fc5a0aa3b307fc276700dd868aca30d76040d4df2e2fbcdd6284e067b6c38f',1151:'a32bd0fbc72c65573442618740c7a672156bab8da9a5396942156d05c3a5699c',1152:'4137b83b7345a2ccd86f2ffe90710a469b899dad9ad7e8e46dd782244e2f11d5'}
m0=9/(2*np.pi*.28)**2
def gaussian_ref(seed,K):
 N=len(K);lam=K+m0;i0=N//2
 rng=np.random.default_rng(seed);rr=rng.standard_normal((6001,4,N))
 z=np.empty(rr.shape,complex);z[:,:,i0]=rr[:,:,i0]
 z[:,:,i0+1:]=(rr[:,:,i0+1:]+1j*rr[:,:,i0-1::-1])/np.sqrt(2)
 z[:,:,:i0]=z[:,:,i0+1:][:,:,::-1].conj()
 a=np.exp(-lam*.002);sigma=np.sqrt(-np.expm1(-2*lam*.002)/lam)
 y=np.empty((3000,4,N),complex)
 for k in range(N):
  init=z[0,:,k]/np.sqrt(lam[k]);innov=sigma[k]*(a[k]*z[1::2,:,k]+z[2::2,:,k])
  y[:,:,k]=lfilter([1],[1,-a[k]**2],innov,axis=0,zi=(a[k]**2*init)[None])[0]
 y=y[1500::10].copy()
 prng=np.random.default_rng(seed+5000000)
 for j in range(4):
  y[:,j]=y[prng.permutation(len(y)),j].copy()
 return y
def cross(*xs):
 return np.mean([np.prod([x[i] for x,i in zip(xs,ix)]) for ix in itertools.permutations(range(len(xs[0])),len(xs))])
def moments(z,R,keys,k2):
 # engineering coordinates z. physical q=z0/sqrt R.
 n=len(keys);zi=n//2;P=next_fast_len(4*R+1);pos=keys[:,2]>=0;neg=np.flatnonzero(~pos);coords=tuple((keys[pos]%P)[:,i] for i in range(3))
 q=z[...,zi].real/np.sqrt(R)
 qq=np.stack([np.mean(q**k,axis=0) for k in (1,2,3,4)],axis=1)
 pow=np.mean(abs(z)**2,axis=0)*R**2  # chain,n; true nonzero physical susceptibility, no centering.
 G=np.mean(np.sum(abs(z)**2*k2/R**3,axis=-1),axis=0)
 # cubic and energy proxies exact static FFT. energy only nonzero-mode field (subtract snapshot q).
 flat=z.reshape(-1,n);c=[];ener=[]
 for j in range(0,len(flat),16):
  f=flat[j:j+16];a=np.zeros((len(f),P,P,P//2+1),complex);a[:,coords[0],coords[1],coords[2]]=f[:,pos]
  phi=irfftn(a,s=(P,)*3,axes=(-3,-2,-1))*P**3
  c.extend(np.mean(phi**3,axis=(-3,-2,-1))/R**1.5)
  phi-=f[:,zi].real[:,None,None,None]
  aa=rfftn(phi*phi,axes=(-3,-2,-1))/P**3
  e=np.empty_like(f);e[:,pos]=aa[:,coords[0],coords[1],coords[2]];e[:,neg]=e[:,n-1-neg].conj();ener.append(e)
 c=np.array(c).reshape(z.shape[:2]).mean(0)
 ee=np.concatenate(ener).reshape(z.shape)
 # energy spin in engineering units (ratio invariant), orbit averages full shells
 ens=[]
 for ni in [1,2,5]:
  ids=k2==ni;x=z[...,ids];e=ee[...,ids]
  ens.append(np.stack([(np.conj(x)*e).real.mean(axis=(0,2)),np.mean(abs(x)**2,axis=(0,2)),np.mean(abs(e)**2,axis=(0,2)),np.mean(abs(x)**4,axis=(0,2))],axis=1))
 return {'q':qq,'power':pow,'G':G,'C3':c,'ens':np.stack(ens,axis=1)}
def exact_ref(R,keys,k2):
 lam=9*k2+m0;s=1/lam;n=len(keys);i0=n//2
 sig=1/(R*m0);q=np.array([0,sig,0,3*sig**2])
 p=R**2*s;G=np.sum(k2*s)/R**3
 # Wick exact energy-square reference expectation: exclude zero legs, sum over full ordered Fourier pairs
 idx={tuple(v):i for i,v in enumerate(keys)};s_nz=s.copy();s_nz[i0]=0
 ens=[]
 for ni in [1,2,5]:
  ids=np.flatnonzero(k2==ni);ev=[]
  for k in ids:
   ev.append(2*sum(s_nz[i]*s_nz[idx[tuple(keys[k]-u)]] for i,u in enumerate(keys) if tuple(keys[k]-u) in idx))
  ens.append([0,float(s[ids].mean()),float(np.mean(ev)),float(2*np.mean(s[ids]**2))])
 return {'q':q,'power':p,'G':G,'C3':0.,'ens':np.array(ens)}
def stats(M,R,keys,k2,r,H):
 q=M['q'];mq=q[:,0].mean()
 # unbiased products for common chain law; finite-burn shared distribution caveat.
 S=q[:,1].mean()-cross(q[:,0],q[:,0])
 fourth=q[:,3].mean()-4*cross(q[:,0],q[:,2])+6*cross(q[:,0],q[:,0],q[:,1])-3*cross(q[:,0],q[:,0],q[:,0],q[:,0])
 third=q[:,2].mean()-3*cross(q[:,0],q[:,1])+2*cross(q[:,0],q[:,0],q[:,0])
 chi=R**3*S
 p=M['power'].mean(0);P1=p[k2==1].mean();shell=[]
 for n2 in sorted(set(k2[k2>0])):
  ids=k2==n2;shell.append({'n2':int(n2),'kappa':np.sqrt(n2)/R,'count':int(ids.sum()),'P':float(p[ids].mean())})
 fit=[]
 for hi in [.8,1.0000001]:
  a=[x for x in shell if .4<=x['kappa']<=hi]
  A=np.array([[1,9*x['kappa']**2]for x in a]);coef=np.linalg.lstsq(A,np.array([1/x['P'] for x in a]),rcond=None)[0]
  fit.append(coef.tolist())
 source=.18*np.sqrt(3)*M['G'].mean();F=H/R**2.5;C=M['C3'].mean();tau=r/R**2
 ens=[]
 for j in range(3):
  num,ps,pe,p4=M['ens'][:,j,:].T;v=cross(ps,ps)
  ens.append({'p_spin_energy':float(num.mean()/np.sqrt(ps.mean()*pe.mean())),'g4':float((2*v-p4.mean())/v)})
 return {'mean_norm':float(mq/np.sqrt(S)),'chi':float(chi),'P1':float(P1),'xi_over_L':float(np.sqrt(max(0,chi/P1-1))/(2*np.pi)),'Binder':float(1-fourth/(3*S*S)),'skew':float(third/S**1.5),'aG':float(source),'balance':float(F+source-tau*mq-C/18),'fit':fit,'energy_shells':ens,'full_shells':shell}
rows=[]
for R,ss in seeds.items():
 keys=np.array([(i,j,k)for i in range(-R,R+1)for j in range(-R,R+1)for k in range(-R,R+1)if i*i+j*j+k*k<=R*R]);k2=np.sum(keys**2,axis=1)
 z=[];ref=[]
 for s in ss:
  f=root/f'R{R}_static_drift_20261227{s}_snapshots.npz';assert hashlib.sha256(f.read_bytes()).hexdigest()==hashes[s]
  z.append(np.load(f)['snapshots']);ref.append(gaussian_ref(202612270000+s,9*k2))
 reference=moments(np.concatenate(ref,axis=1),R,keys,k2)
 exact=exact_ref(R,keys,k2)
 for j in [0,1]:
  raw=moments(np.concatenate([x[j]for x in z],axis=1),R,keys,k2)
  cv={k:raw[k]-reference[k]+exact[k] for k in raw}
  rs={}
  for nm,M in [('raw',raw),('cv',cv)]:
   val=stats(M,R,keys,k2,*params[R])
   loo=[stats({k:np.delete(v,i,axis=0)for k,v in M.items()},R,keys,k2,*params[R])for i in range(8)]
   rt=[stats({k:v[i:i+4]for k,v in M.items()},R,keys,k2,*params[R])for i in [0,4]]
   for t in loo+rt:t.pop('full_shells')
   rs[nm]={'pooled':val,'roots':rt,'leave_one':loo}
  rows.append({'R':R,'level':['coarse','fine'][j],'stats':rs})
print(json.dumps({'scope':'actual unordered separately calibrated R3-5 static archives common-noise analytical Gaussian control only; no actual field chronology, no new acquisitions; finite-burn, independent chain cross products descriptive','rows':rows},indent=2))
