"""Static charge-matched mixing proxies from six existing separately calibrated unordered full-field roots.
No time ordering or new physical calls. No R6. Not a Wilson coefficient/true dynamical projection."""
from pathlib import Path
import sys,itertools,json,hashlib
import numpy as np
from scipy.fft import irfftn,rfftn,next_fast_len
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path('tirg_r75_calibrated_static_raw')
seeds={3:[1131,1132],4:[1141,1142],5:[1151,1152]}
hashes={1131:'a4e2b7d086bbd4aed8ac493e49009e73f7b3defc57c7a83c294b3176b8782bea',1132:'a8fe051b44a4b8766bc6dd4acaa65a8cc78b9275d6064ea99b01076e6da0d617',1141:'57e03820aa18f73e1d827ceda632a1fa8168676b6c362bb2c3270b9bc7eec731',1142:'d1fc5a0aa3b307fc276700dd868aca30d76040d4df2e2fbcdd6284e067b6c38f',1151:'a32bd0fbc72c65573442618740c7a672156bab8da9a5396942156d05c3a5699c',1152:'4137b83b7345a2ccd86f2ffe90710a469b899dad9ad7e8e46dd782244e2f11d5'}
def cross(a,b):
 n=len(a);return (a.sum()*b.sum()-np.sum(a*b))/(n*(n-1))
def calc(y,ener,keys):
   idx={tuple(k):i for i,k in enumerate(keys)}
   orb=[]
   for a,e in itertools.permutations(np.eye(3,dtype=int),2):
    for s,t in itertools.product([1,-1],repeat=2):
     a1=s*a;e1=t*e;b=a1+e1
     orb.append((idx[tuple(a1)],idx[tuple(e1)],idx[tuple(b)]))
   assert len(orb)==24
   ia,ie,ib=np.array(orb).T
   Wstar=y[...,ia]*np.conj(y[...,ib])**2
   Q=y[...,ie]*y[...,ib]
   M=(Wstar*Q).real.mean();G=(abs(Q)**2).mean();W2=(abs(Wstar)**2).mean()
   # Signed proxy only: no taking absolute value to hide field sign.
   overlap=M/np.sqrt(G*W2)
   # raw single camera and all cubic orbit; physical projection ratio not measured from these static data.
   canon=(idx[(1,0,0)],idx[(0,1,0)],idx[(1,1,0)])
   ws=y[...,canon[0]]*np.conj(y[...,canon[2]])**2
   qq=y[...,canon[1]]*y[...,canon[2]]
   cr=(ws*qq).real.mean()/np.sqrt(np.mean(abs(ws)**2)*np.mean(abs(qq)**2))
   k2=(keys**2).sum(1)
   # energy proxy E = P[(X−q)^2], no zero-mode cross term; not renormalized energy primary.
   shell=[]
   for n2 in (1,2,5):
    ids=k2==n2
    xx=y[...,ids];ee=ener[...,ids]
    num=(xx.conj()*ee).real.mean(); den=np.sqrt(np.mean(abs(xx)**2)*np.mean(abs(ee)**2))
    # exact translation charge U(1) forbids anomalous same-sign power squared for n2>0.
    S=np.mean(abs(xx)**2,axis=(0,2));m4=np.mean(abs(xx)**4)
    gauss_norm=2*cross(S,S)
    shell.append(dict(n2=n2,spin_energy_signed=float(num/den),nonGaussian_G4_relative=float((gauss_norm-m4)/cross(S,S)),P=float(np.mean(S))))
   return dict(M=float(M),G=float(G),W2=float(W2),signed_hidden_overlap=float(overlap),single_orientation_signed_hidden_overlap=float(cr),spin_energy_shell=shell)
rows=[]
for R,ss in seeds.items():
  y=[]
  for s in ss:
   f=p/f'R{R}_static_drift_20261227{s}_snapshots.npz';assert hashlib.sha256(f.read_bytes()).hexdigest()==hashes[s]
   y.append(np.load(f)['snapshots'])
  z=np.concatenate(y,axis=2);keys=np.array([(i,j,k) for i in range(-R,R+1) for j in range(-R,R+1) for k in range(-R,R+1) if i*i+j*j+k*k<=R*R])
  P=next_fast_len(4*R+1);pos=keys[:,2]>=0;coords=tuple((keys[pos]%P)[:,i] for i in range(3));neg=np.flatnonzero(~pos);N=len(keys)
  for r in range(2):
   x=z[r];flat=x.reshape(-1,N);out=[]
   for i in range(0,len(flat),16):
    v=flat[i:i+16].copy();v[:,N//2]=0
    a=np.zeros((len(v),P,P,P//2+1),complex);a[:,coords[0],coords[1],coords[2]]=v[:,pos]
    f=irfftn(a,s=(P,)*3,axes=(-3,-2,-1))*P**3
    F=rfftn(f*f,axes=(-3,-2,-1))/P**3
    e=np.empty_like(v);e[:,pos]=F[:,coords[0],coords[1],coords[2]];e[:,neg]=e[:,N-1-neg].conj();out.append(e)
   ener=np.concatenate(out).reshape(x.shape)
   # FFT static pure nonzero wave proxy, no chronology.
   val=calc(x,ener,keys)
   loo=[calc(np.delete(x,i,axis=1),np.delete(ener,i,axis=1),keys) for i in range(8)]
   roots=[calc(x[:,i:i+4],ener[:,i:i+4],keys) for i in [0,4]]
   rows.append(dict(R=R,rate=['coarse','fine'][r],all=val,loo=loo,rootwise=roots))
print(json.dumps({'scope':'separately calibrated previously authorized unordered R3/4/5 roots, static signed overlap proxies with exact symmetry orbit, no actual KL or dynamic coefficient, no new data or R6','rows':rows},indent=2))
