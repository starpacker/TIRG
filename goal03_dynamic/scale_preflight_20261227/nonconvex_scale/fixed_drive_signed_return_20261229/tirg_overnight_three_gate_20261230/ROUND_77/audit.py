"""Static Gaussian control on six existing *unordered* calibrated archives. The reference is
only a linear analytical convolution of already acquired original noise. Apply archive's fixed
permutation to reference, not the inverse to actual data. No chronological raw reconstruction,
no physical integration, no R6/time-odd tests/confirmation. Fixed unit CV; not a physical model."""
from pathlib import Path
import sys,itertools,json,hashlib
import numpy as np
from scipy.signal import lfilter
from scipy.fft import irfftn,rfftn,next_fast_len
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path('tirg_r75_calibrated_static_raw')
seeds={3:[1131,1132],4:[1141,1142],5:[1151,1152]}
hashes={1131:'a4e2b7d086bbd4aed8ac493e49009e73f7b3defc57c7a83c294b3176b8782bea',1132:'a8fe051b44a4b8766bc6dd4acaa65a8cc78b9275d6064ea99b01076e6da0d617',1141:'57e03820aa18f73e1d827ceda632a1fa8168676b6c362bb2c3270b9bc7eec731',1142:'d1fc5a0aa3b307fc276700dd868aca30d76040d4df2e2fbcdd6284e067b6c38f',1151:'a32bd0fbc72c65573442618740c7a672156bab8da9a5396942156d05c3a5699c',1152:'4137b83b7345a2ccd86f2ffe90710a469b899dad9ad7e8e46dd782244e2f11d5'}
def measures(y,keys):
   idx={tuple(k):i for i,k in enumerate(keys)}
   orb=[]
   for a,e in itertools.permutations(np.eye(3,dtype=int),2):
    for s,t in itertools.product([1,-1],repeat=2):
     a1=s*a;e1=t*e;b=a1+e1
     orb.append((idx[tuple(a1)],idx[tuple(e1)],idx[tuple(b)]))
   ia,ie,ib=np.array(orb).T
   Wstar=y[...,ia]*np.conj(y[...,ib])**2;Q=y[...,ie]*y[...,ib]
   return np.stack([(Wstar*Q).real.mean(axis=(0,2)),(abs(Q)**2).mean(axis=(0,2)),(abs(Wstar)**2).mean(axis=(0,2))],axis=-1)
def pval(M):
 m,g,w=M.mean(axis=0)
 return [float(m),float(g),float(w),float(m/np.sqrt(w*g))] if g*w>0 and g>0 else [float(m),float(g),float(w),None]
def Gaussian_ref(seed,K):
 # FieldStrang model reference q=K+m0, exactly the standard initial Gaussian nonzero modes;
 # exact linear OU convolution over original paired Gaussian innovations.
 N=len(K);m0=9/(2*np.pi*.28)**2;lam=K+m0;i0=N//2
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
 assert y.shape==(150,4,N)
 prng=np.random.default_rng(seed+5000000)
 for j in range(4):
  y[:,j]=y[prng.permutation(len(y)),j].copy()
 return y
rows=[]
m0=9/(2*np.pi*.28)**2;l1=9+m0;l2=18+m0
# a,e shell1, b shell2; independent non-conjugate modes.
ref_mean=np.array([0.,1/(l1*l2),2/(l1*l2*l2)])
for R,ss in seeds.items():
 keys=np.array([(i,j,k)for i in range(-R,R+1)for j in range(-R,R+1)for k in range(-R,R+1)if i*i+j*j+k*k<=R*R]);K=9*np.sum(keys**2,axis=1)
 roots=[];ref=[]
 for s in ss:
  f=p/f'R{R}_static_drift_20261227{s}_snapshots.npz';assert hashlib.sha256(f.read_bytes()).hexdigest()==hashes[s]
  roots.append(np.load(f)['snapshots'])
  ref.append(Gaussian_ref(202612270000+s,K))
 for lev in range(2):
  a=np.concatenate([measures(x[lev],keys) for x in roots],axis=0)
  b=np.concatenate([measures(x,keys)for x in ref],axis=0)
  cv=a-b+ref_mean
  corr=np.corrcoef(a[:,0],b[:,0])[0,1]
  d={}
  for k,z in [('raw',a),('reference',b),('cv',cv)]:
   d[k]={'pooled':pval(z),'roots':[pval(z[i:i+4]) for i in (0,4)],'leave_one':[pval(np.delete(z,i,axis=0))for i in range(8)],'chain':z.tolist()}
  rows.append({'R':R,'rate':['coarse','fine'][lev],'corr_numerator':float(corr),'variance_gain':float(np.var(a[:,0],ddof=1)/np.var(cv[:,0],ddof=1)),'measure':d})
print(json.dumps({'scope':'same six previously authorized unordered independent calibration static archives, exact common-noise analytical Gaussian OU control with same archival permutations, reference expectation exact, actual raw order not restored; finite-burn descriptive only','rows':rows},indent=2))
