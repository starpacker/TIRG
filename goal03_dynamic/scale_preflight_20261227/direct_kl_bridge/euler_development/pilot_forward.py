"""Low-cost development surrogate: original nonlinear 123-mode forward drift,
Gaussian start, Euler (not physical steady) and truncated low-Hodge reverse model.
True discrete tangent null, diagnostic Monte Carlo only, no acceptance claim.
"""
import os,sys,json,time,ctypes as ct
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import numpy as np
from scipy.fft import fftn,ifftn
here=Path(__file__).resolve().parent
z=np.load(here/'velocity.npz');keys=z['keys'];q=z['q'];K=np.sum(keys*keys,axis=1)*9;N=len(keys);idx={tuple(k):i for i,k in enumerate(keys)}
assert N==123 and all((keys+keys[::-1]).ravel()==0)
M=13;coords=tuple((keys[:,d]%M).astype(int)for d in range(3));P=keys[:,0]
cam=[idx[(1,0,0)],idx[(1,1,0)],idx[(1,2,0)]];obs=np.array(sorted(cam+[122-j for j in cam]));hidden=np.array([i for i in range(N)if i not in obs])
noise0=json.load(open('/tmp/tirg-active/goal03r4_next/baseline.json'))['development']['camera_noise'];noise_byK=dict(zip([9,18,45],noise0));nu=np.array([noise_byK[int(K[k])]for k in obs])
a=ct.CDLL(str(here/'velocity.so'));ctP=ct.c_void_p;a.evaluate.argtypes=[ct.c_int,ct.c_int]+[ctP]*7
rows=np.ascontiguousarray(z['rows']);lin=np.ascontiguousarray(z['linear']);base=np.ascontiguousarray(z['base'])
def realnoise(rng,b):
  r=rng.standard_normal((b,N));out=np.empty((b,N),complex);out[:,61]=r[:,61]
  out[:,62:]=(r[:,62:]+1j*r[:,60::-1])/np.sqrt(2);out[:,:61]=out[:,62:][:,::-1].conj()
  return out
def fields(X):
  gr=np.zeros((*X.shape[:-1],M,M,M),complex);gr[...,coords[0],coords[1],coords[2]]=X
  return (ifftn(gr,axes=(-3,-2,-1)).real*M**3)
def modes(x):
  a=fftn(x,axes=(-3,-2,-1))/M**3
  return a[...,coords[0],coords[1],coords[2]]
def dot(x,y):return np.sum((x.conj()*y).real,axis=-1)
def vel(X,model):
  Y=X.copy();Y[:,61]-=.824;Y=np.ascontiguousarray(Y)
  U=np.empty_like(Y);V=np.empty_like(Y)
  a.evaluate(len(Y),len(rows),rows.ctypes.data,q.ctypes.data,lin.ctypes.data,base.ctypes.data,Y.ctypes.data,U.ctypes.data,V.ctypes.data)
  assert np.max(abs(V-V[:,::-1].conj()))<1e-10
  return U if model=='U' else V
def obs_noise(rng,b):
  x=realnoise(rng,b)[:,obs]
  return x
nodes,weights=np.polynomial.legendre.leggauss(12);nodes=(1+nodes)/2;weights=weights/2
def pilot(seed,batch=64,n=512,dt=.0005,model='U-Plo-Slo'):
  rng=np.random.default_rng(seed);steps=round(.016/dt);frame=round(.004/dt);assert steps==4*frame
  policies=['hidden','bridge','soft']
  R=[];O=[];maxidentity=0.;clips=0;avg_v=0.;begin=time.time()
  for start in range(0,n,batch):
    b=min(batch,n-start)
    X=realnoise(rng,b)/np.sqrt(q)[None,:];X[:,61]+=.824
    H=np.zeros((3,b,N),complex);Z=np.ones(b);null=np.zeros((3,b))
    cameras=[]
    eta=obs_noise(rng,b);cameras.append(X[:,obs]+eta*np.sqrt(nu))
    for j in range(steps):
      XF=fields(X);KXF=fields(X*K)
      B=-(1+K)*X+.02*(modes(XF*KXF)-.5*K*modes(XF*XF))-modes(XF**3)/6
      Xnorm=np.linalg.norm(X,axis=1);assert np.max(Xnorm)<10
      V=vel(X,model)
      norm=np.linalg.norm(V,axis=1);avg_v+=np.sum(norm**2)
      clips+=np.sum(norm>5);V*=np.minimum(1,5/np.maximum(norm,1e-30))[:,None]
      theta=-np.sqrt(2*dt)*V
      xi=realnoise(rng,b)
      v=dot(theta,xi);r=dot(theta,theta)
      ex=np.exp(v[:,None]*nodes[None,:]-.5*r[:,None]*nodes[None,:]**2)
      A=ex@weights;D=ex@(weights*nodes)
      Zn=Z*np.exp(v-r/2)
      w=Z[:,None]*A[:,None]*theta
      check=Z*(A*v-D*r)-(Zn-Z)
      maxidentity=max(maxidentity,float(np.max(abs(check))))
      # Compute the exact derivative of the Euler forward map, applied jointly to 3 controls.
      HF=fields(H);KHF=fields(H*K)
      DB=-(1+K)*H+.02*(modes(HF*KXF[None]+XF[None]*KHF)-K*modes(XF[None]*HF))-.5*modes(XF[None]**2*HF)
      aH=H+dt*DB
      remain=frame-(j%frame)
      c=np.stack([np.ones(len(obs)),np.ones(len(obs))/remain,1/(remain+nu/(2*dt))])
      u=np.broadcast_to(w[None],H.shape).copy()
      u[:,:,obs]=(1-c[:,None,:])*w[None,:,obs]-c[:,None,:]*aH[:,:,obs]/np.sqrt(2*dt)
      zstep=dot(u,xi[None])-Z[None]*D[None]*(r[None]-np.sum(c[:,None,:]*abs(theta[None,:,obs])**2,axis=-1))
      null+=zstep
      H=aH+np.sqrt(2*dt)*u
      X=X+dt*B+np.sqrt(2*dt)*xi
      Z=Zn
      if (j+1)%frame==0:
        eta=obs_noise(rng,b);cameras.append(X[:,obs]+eta*np.sqrt(nu))
        assert np.max(abs(H[:2,:,obs]))<1e-12
        null+=dot(-H[:,:,obs]/np.sqrt(nu),eta[None])
    R.append(np.column_stack([Z-1,((Z-1)[None]-null).T]))
    O.append(np.stack(cameras,axis=1))
  r=np.concatenate(R);o=np.concatenate(O)
  print(seed,'dt',dt,'model',model,'n',n,'raw/control mse',np.mean(r*r,axis=0),'mean',r.mean(axis=0),'maxidentity',maxidentity,'clips',clips,'sec',time.time()-begin,flush=True)
  return r,o,dict(seed=seed,dt=dt,model=model,n=n,raw_and_null_MSE=np.mean(r*r,axis=0).tolist(),mean=r.mean(axis=0).tolist(),likelihood_step_identity_error=maxidentity,velocity_cap_hits=int(clips),mean_v2=float(avg_v/(n*steps)),elapsed=time.time()-begin)
def features(C):
  a,d,c=[C[:,:,list(obs).index(k)]for k in cam]
  # Resonance uses conjugate d in a+c+2(-d)=0.
  g=a*d.conj()**2;f=c
  W=[np.mean((g[:,:-1]*f[:,1:]-f[:,:-1]*g[:,1:]).real,axis=1)]
  for x,y in [(a,d),(a,c),(d,c)]:
    p,q=abs(x)**2,abs(y)**2
    W.append(np.mean(p[:,:-1]*q[:,1:]-q[:,:-1]*p[:,1:],axis=1))
  return np.array(W).T
def fit(train,held,Ctrain,Cheld):
  A=features(Ctrain);B=features(Cheld)
  center=A.mean(axis=0);scale=A.std(axis=0);A=(A-center)/scale;B=(B-center)/scale
  result=[]
  for i in range(train.shape[1]):
    w=np.linalg.lstsq(A,train[:,i],rcond=1e-10)[0]
    tr=train[:,i]-A@w;te=held[:,i]-B@w
    result.append(dict(weights=w.tolist(),train_residual_MSE=float(np.mean(tr*tr)),held_residual_MSE=float(np.mean(te*te)),held_baseline=float(np.mean(held[:,i]**2))))
  return result
def main():
  n=int(sys.argv[1])if len(sys.argv)>1 else 512
  model=sys.argv[2]if len(sys.argv)>2 else 'U-Plo-Slo'
  dt=float(sys.argv[3])if len(sys.argv)>3 else .0005
  r1,o1,s1=pilot(202612270306,n=n,dt=dt,model=model)
  r2,o2,s2=pilot(202612270307,n=n,dt=dt,model=model)
  ret=dict(scope='Gaussian initial development Euler surrogate, exact discrete conditional-null identity except numerical quadrature; not stationary physical KL or proof; model omits high Hodge corrections',policies=['raw','hidden','bridge','soft'],train=s1,held=s2,fit=fit(r1,r2,o1,o2))
  fname=here/f'pilot_{model}_{dt}_{n}.json';fname.write_text(json.dumps(ret,indent=2)+'\n')
  np.savez_compressed(here/f'diagnostic_{model}_{dt}_{n}.npz',train_r=r1,held_r=r2,train_C=o1,held_C=o2)
  print(json.dumps(ret,indent=2),flush=True)
if __name__=='__main__':main()
