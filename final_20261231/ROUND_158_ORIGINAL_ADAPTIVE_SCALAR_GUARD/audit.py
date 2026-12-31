"""Retrospective original F=0 static development only. No physical integration/time order/confirmation.
Finite empirical scalar trial-family R153 surrogate bounds. NOT a population or critical gate result.
"""
import numpy as np,itertools,json,hashlib
from pathlib import Path
from scipy.linalg import eigh
paths={4:'first_gate_R4_static_preflight_raw_20261230',5:'first_gate_R5_matched_raw_20261230'}
s,kc,b,reserve,eps=.095,.8,.1,.05,.5
alpha=(1-4*s)/6; ds=9-.5832/s; gamma=b*s/6/(b+.5832/s);gcoef=gamma*(1-eps)
degree=4
powers=[(i,j) for i in range(degree+1) for j in range(degree+1-i)]
def eval_basis(q,z,mu,sd):
 x=(q-mu[0])/sd[0];y=(z-mu[1])/sd[1]
 B=np.stack([x**i*y**j for i,j in powers],axis=-1)
 Bq=np.stack([i*x**(i-1)*y**j/sd[0] if i else 0*x for i,j in powers],axis=-1)
 Bz=np.stack([j*x**i*y**(j-1)/sd[1] if j else 0*x for i,j in powers],axis=-1)
 return B,Bq,Bz
def mats(q,z,Q,G,A,D,mu,sd):
 B,Bq,Bz=eval_basis(q,z,mu,sd)
 n=len(q)
 lower=A*alpha*z*z/(A*z+alpha*Q)
 wz=alpha*z+gcoef*G
 upper=A*wz/(A+wz)
 # exact state-energy for a(q,z): a_q^2 +4q a_q a_z +4z a_z^2.
 # use positive factorization to avoid cancellation.
 vv=Bq+2*q[:,None]*Bz
 kk=vv.T@vv/n+(Bz.T@(4*np.maximum(z-q*q,0)[:,None]*Bz))/n
 mass=B.T@B/n
 Lo=D*kk+B.T@(lower[:,None]*B)/n
 Hi=D*kk+B.T@(upper[:,None]*B)/n
 return mass,Lo,Hi
def solve(m,C):
 w,v=eigh(m)
 keep=w>max(w)*1e-10
 Z=v[:,keep]/np.sqrt(w[keep])[None,:]
 vals,vec=eigh(Z.T@C@Z)
 return float(vals[0]),Z@vec[:,0],int(keep.sum()),float(w[keep].max()/w[keep].min())
def val(v,m,C):
 return float((v@C@v)/(v@m@v))
rows=[]
for R,path in paths.items():
 p=Path(path)/'STATIC_DEVELOPMENT.npz'; sha=hashlib.sha256(p.read_bytes()).hexdigest()
 d=np.load(p)
 for j,tau in enumerate(d['taus']):
  beta=-float(tau);A=(1-s)*((ds-b)*kc*kc-beta-reserve)
  for l,lev in enumerate(['coarse','fine']):
   arr=d['physical_scalar'][:,l,j]
   q,fluct,G,c3,d4,*_=np.moveaxis(arr,-1,0)
   Q=q**4+6*q*q*fluct+4*q*c3+d4;z=arr[:,:,8]
   assert (Q-z*z>=-1e-8).all() and (z-q*q>=-1e-8).all()
   assert np.min(G)>=-1e-10
   out=[]
   for train in itertools.combinations(range(4),2):
    test=tuple(set(range(4))-set(train))
    def subset(indices):return tuple(v[:,indices].reshape(-1) for v in (q,z,Q,G))
    tr=subset(train);te=subset(test)
    mu=[float(tr[0].mean()),float(tr[1].mean())];sd=[float(tr[0].std()),float(tr[1].std())]
    mt,lt,ut=mats(*tr,A,1/R**3,mu,sd);mv,lv,uv=mats(*te,A,1/R**3,mu,sd)
    vL,wL,nL,kL=solve(mt,lt);vU,wU,nU,kU=solve(mt,ut)
    out.append(dict(train=list(train),test=list(test),mu=mu,sd=sd,rank=nL,condition=kL,
                    train_lower=vL,train_upper=vU,test_for_lower=[val(wL,mv,lv),val(wL,mv,uv)],
                    test_for_upper=[val(wU,mv,lv),val(wU,mv,uv)],
                    lower_vector=wL.tolist(),upper_vector=wU.tolist()))
   rows.append(dict(R=R,beta=beta,level=lev,A=A,sha256=sha,
     nominal_uniform_lower=float(np.mean(A*alpha*z*z/(A*z+alpha*Q))),
     nominal_uniform_upper=float(np.mean(A*(alpha*z+gcoef*G)/(A+alpha*z+gcoef*G))),
     splits=out))
print(json.dumps(dict(scope='retrospective finite-burn ORIGINAL zero-field development, polynomial trial subspace only, no physical runs, no time correlations, no confirmation',params=dict(s=s,kc=kc,b=b,reserve=reserve,epsilon0=eps,degree=degree,alpha=alpha,gradient_coefficient=gcoef),powers=powers,rows=rows),indent=2))
