"""Tiny nonstationary Euler development pilot with complete archived third-Hodge modeled reverse.
Fused float evaluator of same polynomial, no strict continuum price applied to sampled paths.
"""
import os,sys,json,ctypes as ct,struct,subprocess,time
from pathlib import Path
import numpy as np
from pilot_forward import realnoise,fields,modes,dot,vel,K,q,N,obs,nu,idx,keys
from ou_cubic_lift import split,scoregrad
from second_poly import polynomial
here=Path(__file__).resolve().parent
ROOT=Path('/tmp/tirg-active/goal03_dynamic');SRC=Path('/tmp/tirg-restore-addons/goal03_dynamic/density_hodge_product')
sys.path[:0]=[str(ROOT/'density_hodge_second'),str(SRC)]
from euclid_full_residual import entries,group,vectors,hd
assert list(map(tuple,keys))==list(vectors)
P=ct.c_void_p
subprocess.run(['cc','-O3','-shared','-fPIC',str(here/'full_velocity.c'),'-o',str(here/'full_velocity.so')],check=True)
lib=ct.CDLL(str(here/'full_velocity.so'));lib.prepare.argtypes=[ct.c_int,P,P,P];lib.fields.argtypes=[ct.c_int,P,P,P,P];lib.kcontract.argtypes=[ct.c_int,P,P,P];lib.countp.restype=lib.countk.restype=ct.c_size_t
raw=entries();gg=b''.join(g[:123]for g in group);assert lib.prepare(11592,raw,gg,q.ctypes.data)==0
print('full model terms',lib.countp(),lib.countk(),flush=True)
# H contraction exact original kernel.
ii=[];kk=[];jj=[];hh=[]
for k in vectors:
 for i in vectors:
  leg=hd.sub(k,i)
  if leg in hd.K:
   h=float(hd.h(i,k))
   if h:ii.append(idx[i]);kk.append(idx[k]);jj.append(idx[leg]);hh.append(h)
ii=np.array(ii);kk=np.array(kk);jj=np.array(jj);hh=np.array(hh)
def full(X):
 y=X.copy();y[:,61]-=.824;y=np.ascontiguousarray(y)
 G=np.empty_like(y);P0=np.empty_like(y);A3=np.empty_like(y)
 lib.fields(len(y),y.ctypes.data,G.ctypes.data,P0.ctypes.data,A3.ctypes.data)
 R=np.empty_like(y);lib.kcontract(len(y),y.ctypes.data,G.ctypes.data,R.ctypes.data)
 for i in range(len(y)):np.add.at(R[i],kk,hh*y[i,jj]*P0[i,ii])
 R-=A3
 U=vel(X,'U');v=U-P0-R/2
 assert np.max(abs(v-v[:,::-1].conj()))<1e-9
 return v,R,P0
def run(seed,n=8,dt=.0005):
 rng=np.random.default_rng(seed);steps=round(.016/dt);frame=round(.004/dt)
 x0=realnoise(rng,n);xi=np.array([realnoise(rng,n)for _ in range(steps)])
 S,v0,V=split(x0,xi,dt);_,g0,g=scoregrad(x0,xi,dt);R=dot(g0,v0)+np.sum(dot(g,V),axis=0)
 z2=.5*(S*S-R);F=polynomial(x0,xi,dt,False)
 X=x0/np.sqrt(q);X[:,61]+=.824;H=(1+.5*S[:,None])*v0/np.sqrt(q);W=(1+.5*S[None,:,None])*V
 Z=np.ones(n);Zlo=np.ones(n);zc=S+z2;rr=[];dp=[];vp=[];begin=time.time()
 eta=realnoise(rng,n)[:,obs]
 for j in range(steps):
  XF=fields(X);KXF=fields(X*K);HF=fields(H);KHF=fields(H*K)
  B=-(1+K)*X+.02*(modes(XF*KXF)-.5*K*modes(XF*XF))-modes(XF**3)/6
  DB=-(1+K)*H+.02*(modes(HF*KXF+XF*KHF)-K*modes(XF*HF))-.5*modes(XF**2*HF)
  v,r0,p0=full(X);vlo=vel(X,'U-Plo-Slo');rr.append(np.sum(abs(r0)**2,axis=1));dp.append(np.sum(abs(v-vlo)**2,axis=1));vp.append(np.sum(abs(v)**2,axis=1))
  for v0,Z0 in ((v,Z),(vlo,Zlo)):
    v0*=np.minimum(1,5/np.maximum(np.linalg.norm(v0,axis=1),1e-30))[:,None]
    theta=-np.sqrt(2*dt)*v0;Z0*=np.exp(dot(theta,xi[j])-.5*dot(theta,theta))
  X=X+dt*B+np.sqrt(2*dt)*xi[j];H=H+dt*DB+np.sqrt(2*dt)*W[j]
  if (j+1)%frame==0:
   eta=realnoise(rng,n)[:,obs];zc+=dot(-H[:,obs]/np.sqrt(nu),eta)
  if (j+1)%8==0:print(seed,j+1,'elapsed',time.time()-begin,flush=True)
 ret=dict(scope='tiny Gaussian-start original drift Euler development only; full modeled polynomial versus low-rank modeled polynomial; no physical stationary KL',seed=seed,n=n,dt=dt,R0_rms=float(np.sqrt(np.mean(rr))),velocity_full_minus_low_rms=float(np.sqrt(np.mean(dp))),v_full_rms=float(np.sqrt(np.mean(vp))),full_raw_MSE=float(np.mean((Z-1)**2)),low_raw_MSE=float(np.mean((Zlo-1)**2)),full_minus_low_likelihood_MSE=float(np.mean((Z-Zlo)**2)),full_product_lift_MSE=float(np.mean((Z-1-zc)**2)),low_product_lift_MSE=float(np.mean((Zlo-1-zc)**2)),full_minus_low_poly_MSE=float(np.mean((Z-1-S-F)**2)),low_poly_MSE=float(np.mean((Zlo-1-S-F)**2)),elapsed=time.time()-begin)
 print(ret,flush=True);return ret
if __name__=='__main__':
 import sys
 n=int(sys.argv[1])if len(sys.argv)>1 else 8
 out=[]
 for seed in (202612270338,202612270339):
  out.append(run(seed,n));(here/'full_model_pilot.json').write_text(json.dumps(out,indent=2)+'\n')
 lib.release()
