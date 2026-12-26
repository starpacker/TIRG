"""Original finite-box mass parameter derivative development; no stationary/continuum certification."""
import os,sys,time,json
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'direct_kl_bridge/euler_development'))
from pilot_forward import realnoise,fields,modes,K,q,keys,idx,nu
G=np.array([.02,-.02,0.])[:,None,None]
ca=[idx[k]for k in ((1,0,0),(1,1,0),(1,2,0))]
cb=[idx[k]for k in ((1,0,0),(1,1,0),(-2,-1,0))]
noise=np.array([nu[0],nu[1],nu[2]]) # verify explicit by shell below
# original noise config indexed by shell of actual positive modes
baseline=json.load(open('/tmp/tirg-active/goal03r4_next/baseline.json'))
n_by=dict(zip([9,18,45],baseline['development']['camera_noise']))
noise=np.array([n_by[int(K[k])]for k in ca])
def kernels(dt):
 return np.exp(-q*dt),-np.expm1(-q*dt)/q,np.sqrt(-np.expm1(-2*q*dt)/q)
def defect(X,H,rho=0.):
 # physical b_rho=-(1+rho+K)X+g Pi|grad X|²-Pi X³/6, tangent d/d rho.
 XF=fields(X);KXF=fields(X*K);HF=fields(H);KHF=fields(H*K)
 D=(q-(1+rho+K))*X+G*(modes(XF*KXF)-.5*K*modes(XF*XF))-modes(XF**3)/6
 DH=(q-(1+rho+K))*H-X+G*(modes(HF*KXF+XF*KHF)-K*modes(XF*HF))-.5*modes(XF**2*HF)
 return D,DH
def step(X,H,z,dt,rho=0.):
 a,b,c=kernels(dt);D,DH=defect(X,H,rho)
 return a*X+b*D+c*z[None],a*H+b*DH
def valt(X,H,indices,noise_correct=True):
 # (sign,batch,time,mode), analytic chain rule through original raw polynomial witnesses
 x=X[...,indices];h=H[...,indices]
 return x,h
def feature(X,H,eps=None):
 # film shape (sign,batch,5,123); shared proper complex detector noise
 a=X[...,ca];b=X[...,cb];u=H[...,ca];v=H[...,cb]
 if eps is not None:
  # eps full mode, with shell-specific noise. Noise independent of mass parameter.
  a=a+eps[None,...,ca]*np.sqrt(noise);b=b+eps[None,...,cb]*np.sqrt(noise)
 def edge(f,g,df,dg):
  return np.mean((g[...,:-1]*f[...,1:]-f[...,:-1]*g[...,1:]).real,axis=-1),np.mean((dg[...,:-1]*f[...,1:]+g[...,:-1]*df[...,1:]-df[...,:-1]*g[...,1:]-f[...,:-1]*dg[...,1:]).real,axis=-1)
 a0,d,c=a[...,0],a[...,1],a[...,2];u0,v0,w0=u[...,0],u[...,1],u[...,2]
 rows=[];dr=[]
 # canonical original A single resonance
 f=c;g=a0*d.conj()**2;df=w0;dg=u0*d.conj()**2+2*a0*d.conj()*v0.conj()
 z,dz=edge(f,g,df,dg);rows.append(z);dr.append(dz)
 for i,j in [(0,1),(0,2),(1,2)]:
  f,g=abs(a[...,i])**2,abs(a[...,j])**2
  if eps is None:f+=noise[i];g+=noise[j]
  df=2*(a[...,i].conj()*u[...,i]).real;dg=2*(a[...,j].conj()*u[...,j]).real
  z,dz=edge(f,g,df,dg);rows.append(z);dr.append(dz)
 # exact B fixed triad weighting from density_tri_lag/report: h w_i/I_i(h)
 h0=.004;wi=np.array([-.115,-.195,-.92]);ui=np.array([12,21,48]);ji=81-ui
 cli=h0*wi/((np.exp(-ui*h0)-np.exp(-ji*h0))/(ji-ui))
 zz=dz=0.
 for i in range(3):
  j,l=[j for j in range(3)if j!=i]
  f=b[...,i];g=b[...,j]*b[...,l];df=v[...,i];dg=v[...,j]*b[...,l]+b[...,j]*v[...,l]
  z,d=edge(f,g,df,dg);zz=zz+cli[i]*z;dz=dz+cli[i]*d
 rows.append(zz);dr.append(dz)
 return np.stack(rows,axis=-1),np.stack(dr,axis=-1)
def estimators(F):
 # A parity-even, passive reversible zero at stationarity; B triad odd under global sign.
 out=np.stack([F[0],F[0]-F[2],(F[0]+F[1])/2-F[2],(F[0]-F[1])/2],axis=0)
 return out
def summary(x):
 mean=x.mean(axis=1);sd=x.std(axis=1,ddof=1)
 return dict(mean=mean.tolist(),sd=sd.tolist(),variance_gain=(sd[0]**2/np.maximum(sd**2,1e-300)).tolist())
def run(seed,n=64,burn=6.,db=.01,dt=.0005):
 rng=np.random.default_rng(seed);t0=time.time()
 x0=realnoise(rng,n)/np.sqrt(q)
 X=np.repeat(x0[None],3,axis=0);H=np.zeros_like(X)
 for j in range(round(burn/db)):
  X,H=step(X,H,realnoise(rng,n),db)
  assert np.max(np.linalg.norm(X,axis=-1))<12
  if (j+1)%200==0:print('burn',seed,j+1,time.time()-t0,flush=True)
 film=[X.copy()];tang=[H.copy()]
 for j in range(round(.016/dt)):
  X,H=step(X,H,realnoise(rng,n),dt)
  if (j+1)%round(.004/dt)==0:film.append(X.copy());tang.append(H.copy())
 film=np.stack(film,axis=2);tang=np.stack(tang,axis=2)
 eps=np.stack([realnoise(rng,n)for _ in range(5)],axis=1)
 F,dF=feature(film,tang);Fno,dFno=feature(film,tang,eps)
 # chain rule check for actual polynomial derivative
 eps1=1e-5
 check=np.max(abs((feature(film+eps1*tang,tang)[0]-feature(film-eps1*tang,tang)[0])/(2*eps1)-dF))
 ret=dict(scope='paired finite-burn exponential Euler mass tangent at original fixed box and same 5 frames, not critical scale or stationary continuum certified',seed=seed,n=n,burn=burn,burn_dt=db,movie_dt=dt,features=['A_resonance','A_pair_ad','A_pair_ac','A_pair_dc','B_weighted_triad'],estimators=['raw_plus','plus_minus_passive','even_minus_passive','odd_half_difference'],derivative=summary(estimators(dF)),noisy_derivative=summary(estimators(dFno)),means=summary(estimators(F)),noise_derivative_chaincheck=float(check),mass_tangent_rms=float(np.sqrt(np.mean(np.sum(abs(tang)**2,axis=-1)))),seconds=time.time()-t0)
 print(json.dumps(ret),flush=True);return ret
if __name__=='__main__':
 n=int(sys.argv[1])if len(sys.argv)>1 else 64
 out=[]
 for s,db,dt in [(202612270406,.012,.001),(202612270407,.006,.0005)]:
  out.append(run(s,n,6.,db,dt));(here/'mass_tangent.json').write_text(json.dumps(out,indent=2)+'\n')
