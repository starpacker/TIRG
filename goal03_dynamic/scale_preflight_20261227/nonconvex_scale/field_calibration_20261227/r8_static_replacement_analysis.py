"""Static common-noise control on two newly authorized unordered R8 independently calibrated static roots.
No raw chronology restored: static reference receives original archive permutation only.
No nonlinear integration, R6, time-odd observable or confirmation."""
from pathlib import Path
import itertools,sys,json,hashlib
import numpy as np
from scipy.signal import lfilter
from scipy.fft import irfftn,rfftn,next_fast_len
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('replacement_raw')
seeds={8:[202612310813,202612310814]}
params={8:(-9.999687197681784,-25.38146681265667)}
m0=9/(2*np.pi*.28)**2
def gaussian_ref(seed,K):
    # Exact common-noise analytical convolution, already used acquisitions' seed;
    # only reference receives original permutation. No actual chronology reconstructed.
    N=len(K);lam=K+m0;i0=N//2;rng=np.random.default_rng(seed)
    def rn():
      r=rng.standard_normal((4,N));z=np.empty(r.shape,complex);z[:,i0]=r[:,i0];z[:,i0+1:]=(r[:,i0+1:]+1j*r[:,i0-1::-1])/np.sqrt(2);z[:,:i0]=z[:,i0+1:][:,::-1].conj();return z
    y=rn()/np.sqrt(lam)
    a=np.exp(-lam*.002);sigma=np.sqrt(-np.expm1(-2*lam*.002)/lam)
    out=[]
    for i in range(2900):
      z1=rn();z2=rn();y=a*a*y+sigma*(a*z1+z2)
      if i>=1500 and (i-1500)%10==0:out.append(y.copy())
    y=np.array(out);assert y.shape==(140,4,N)
    prng=np.random.default_rng(seed+5000000)
    for j in range(4):y[:,j]=y[prng.permutation(len(y)),j].copy()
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
 # hidden static triangle: average full fixed cubic rotation orbit, no chronology.
 idx={tuple(k):i for i,k in enumerate(keys)};orb=[]
 for a,e in itertools.permutations(np.eye(3,dtype=int),2):
  for u,v in itertools.product([1,-1],repeat=2):
   A=u*a;E=v*e;B=A+E;orb.append((idx[tuple(A)],idx[tuple(E)],idx[tuple(B)]))
 ia,ie,ib=np.array(orb).T
 W=z[...,ia]*np.conj(z[...,ib])**2;Q=z[...,ie]*z[...,ib]
 hid=np.stack([(W*Q).real.mean(axis=(0,2)),(abs(Q)**2).mean(axis=(0,2)),(abs(W)**2).mean(axis=(0,2))],axis=1)
 return {'q':qq,'power':pow,'G':G,'C3':c,'ens':np.stack(ens,axis=1),'hidden':hid}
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
 l1=9+m0;l2=18+m0
 return {'q':q,'power':p,'G':G,'C3':0.,'ens':np.array(ens),'hidden':np.array([0.,1/(l1*l2),2/(l1*l2*l2)])}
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
 mh,gh,wh=M['hidden'].mean(0)
 return {'hidden_M':float(mh),'hidden_G':float(gh),'hidden_W2':float(wh),'hidden_signed_p':float(mh/np.sqrt(gh*wh)) if gh>0 and wh>0 else None,'mean_norm':float(mq/np.sqrt(S)),'chi':float(chi),'P1':float(P1),'xi_over_L':float(np.sqrt(max(0,chi/P1-1))/(2*np.pi)),'Binder':float(1-fourth/(3*S*S)),'skew':float(third/S**1.5),'aG':float(source),'balance':float(F+source-tau*mq-C/18),'fit':fit,'energy_shells':ens,'full_shells':shell}
rows=[]
for R,ss in seeds.items():
 keys=np.array([(i,j,k)for i in range(-R,R+1)for j in range(-R,R+1)for k in range(-R,R+1)if i*i+j*j+k*k<=R*R]);k2=np.sum(keys**2,axis=1)
 z=[];ref=[]
 for s in ss:
  f=root/f'R8_{s}_unordered_static.npz';receipt=json.loads((root/f'R8_{s}_RECEIPT.json').read_text())
  assert receipt['completed_updates']==receipt['attempted_updates']==receipt['cap']==34800 and receipt['seed']==s
  assert hashlib.sha256(f.read_bytes()).hexdigest()==receipt['sha256']
  zz=np.load(f)['snapshots'];assert zz.shape==(2,140,4,len(keys));z.append(zz);ref.append(gaussian_ref(s,9*k2))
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
print(json.dumps({'scope':'actual unordered separately calibrated R8 replacement static archives common-noise analytical Gaussian control only; no actual field chronology, no new acquisitions; finite-burn, independent chain cross products descriptive','rows':rows},indent=2))
