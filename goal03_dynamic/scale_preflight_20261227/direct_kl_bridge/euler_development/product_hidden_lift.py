"""Same cubic OU global null, lifted by observed drift innovation compensation.
Hutchinson trace of anticipative correction via exact polynomial JVP (diagnostic).
"""
import os,sys,json,time
from pathlib import Path
import numpy as np
from ou_cubic_lift import split,scoregrad
from pilot_forward import realnoise,fields,modes,dot,vel,K,q,N,obs,hidden,nu
here=Path(__file__).resolve().parent
def run(seed,n=128,dt=.0005,npb=4):
 rng=np.random.default_rng(seed);steps=round(.016/dt);frame=round(.004/dt)
 chunks=[];begin=time.time()
 for i in range(0,n,16):
    b=min(16,n-i);seed0=realnoise(rng,b);xi=np.array([realnoise(rng,b)for j in range(steps)])
    S,v0,V=split(seed0,xi,dt)
    _,dg0,dg=scoregrad(seed0,xi,dt);R=dot(dg0,v0)+np.sum(dot(dg,V),axis=0);gDot=np.zeros(b)
    # Standard independent normal probes only in real visible driving coordinates, covariance identity.
    probes=np.array([[realnoise(rng,b)for j in range(steps)]for l in range(npb)])
    probes[:,:,:,hidden]=0
    # v0 is quadratic polynomial in Gaussian inputs: symmetric difference exact as polynomial.
    d0=[];dV=[]
    for l in range(npb):
      _,up,vp=split(seed0,xi+probes[l],dt);_,um,vm=split(seed0,xi-probes[l],dt)
      d0.append((up-um)/2);dV.append((vp-vm)/2)
    dV=np.array(dV)
    X=seed0/np.sqrt(q);X[:,61]+=.824;h=v0/np.sqrt(q)
    dX=np.zeros((npb,b,N),complex);dh=np.array(d0)/np.sqrt(q)
    Z=np.ones(b);uDot=np.zeros(b);trace=np.zeros((npb,b))
    for j in range(steps):
      XF=fields(X);KXF=fields(X*K);HF=fields(h);KHF=fields(h*K)
      B=-(1+K)*X+.02*(modes(XF*KXF)-.5*K*modes(XF*XF))-modes(XF**3)/6
      def DB(H):
        HF=fields(H);KHF=fields(H*K)
        return -(1+K)*H+.02*(modes(HF*KXF+XF*KHF)-K*modes(XF*HF))-.5*modes(XF**2*HF)
      Dh=DB(h);aa=h+dt*Dh
      uc=-aa[:,obs]/np.sqrt(2*dt);uDot+=dot(uc,xi[j][:,obs]);gDot+=dot(uc,dg[j][:,obs])
      dXF=fields(dX);dKXF=fields(dX*K)
      D2=.02*(modes(dXF*KHF+HF*dKXF)-K*modes(dXF*HF))-modes(XF*dXF*HF)
      daa=dh+dt*(DB(dh)+D2)
      duc=-daa[:,:,obs]/np.sqrt(2*dt)
      trace+=dot(duc,probes[:,j][:,:,obs])
      v=vel(X,'U-Plo-Slo');v*=np.minimum(1,5/np.maximum(np.linalg.norm(v,axis=1),1e-30))[:,None]
      theta=-np.sqrt(2*dt)*v;Z*=np.exp(dot(theta,xi[j])-.5*dot(theta,theta))
      X=X+dt*B+np.sqrt(2*dt)*xi[j];h=aa+np.sqrt(2*dt)*V[j];h[:,obs]=0
      dX=dX+dt*DB(dX)+np.sqrt(2*dt)*probes[:,j]
      dh=daa+np.sqrt(2*dt)*dV[:,j];dh[:,:,obs]=0
    z=S+uDot-trace.mean(axis=0)
    z2=.5*(S*z-R-gDot)
    chunks.append(np.column_stack([Z-1,Z-1-S,Z-1-z,S,uDot,trace.T,Z-1-z-z2]))
 x=np.concatenate(chunks)
 res=dict(seed=seed,n=n,dt=dt,probes=npb,scope='Gaussian initial Euler with low-Hodge velocity; exact tangent divergence in expectation over independent trace probes; not stationary KL',raw_MSE=float(np.mean(x[:,0]**2)),invalid_OU_score_only_MSE=float(np.mean(x[:,1]**2)),lifted_residual_MSE=float(np.mean(x[:,2]**2)),mean_null=float(np.mean(x[:,0]-x[:,2])),trace_probe_variance_mean=float(np.mean(np.var(x[:,5:5+npb],axis=1,ddof=1)))if npb>1 else None,second_product_hidden_lift_MSE=float(np.mean(x[:,-1]**2)),seconds=time.time()-begin)
 print(res,flush=True);return res
if __name__=='__main__':
 n=int(sys.argv[1])if len(sys.argv)>1 else 128
 out=[run(202612270314,n,npb=4),run(202612270315,n,npb=4)]
 (here/'product_hidden_lift.json').write_text(json.dumps(out,indent=2)+'\n')
