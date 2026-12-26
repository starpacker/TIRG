"""Hidden gradient of remaining second-order polynomial after deterministic product null."""
import numpy as np
from pathlib import Path
import json
from pilot_forward import realnoise,dot,obs,hidden
from ou_cubic_lift import split,scoregrad
from second_poly import polynomial
def value_gradient(seed,xi,dt):
 F,f0,fg=polynomial(seed,xi,dt)
 S,v0,V=split(seed,xi,dt);_,g0,g=scoregrad(seed,xi,dt)
 R=dot(g0,v0)+np.sum(dot(g,V),axis=0)
 # R derivative: Hess S * v0 + derivative of hidden potential gradient v0 applied to Q grad S.
 _,hp0,hp=scoregrad(seed+v0,xi+V,dt)
 _,hm0,hm=scoregrad(seed-v0,xi-V,dt)
 H0=(hp0-hm0)/2;H=(hp-hm)/2
 gg0=g0.copy();gg=g.copy();gg0[:,obs]=0;gg[:,:,obs]=0
 _,vp0,vp=split(seed+gg0,xi+gg,dt)
 _,vm0,vm=split(seed-gg0,xi-gg,dt)
 G0=(vp0-vm0)/2;G=(vp-vm)/2
 a=f0-S[:,None]*g0+.5*(H0+G0)
 b=fg-S[None,:,None]*g+.5*(H+G)
 a[:,obs]=0;b[:,:,obs]=0
 return F-.5*(S*S-R),a,b
if __name__=='__main__':
 from rem_parity import rem
 rng=np.random.default_rng(202612270329);n=32;b=2;dt=.0005
 x=realnoise(rng,b);z=np.array([realnoise(rng,b)for _ in range(n)])
 h=realnoise(rng,b);g=np.array([realnoise(rng,b)for _ in range(n)]);h[:,obs]=0;g[:,:,obs]=0
 f,p0,p1=value_gradient(x,z,dt);d=dot(p0,h)+np.sum(dot(p1,g),axis=0)
 e=.001;vals=[rem(x+k*e*h,z+k*e*g,dt)for k in [-3,-2,-1,1,2,3]]
 ref=(-vals[0]+9*vals[1]-45*vals[2]+45*vals[3]-9*vals[4]+vals[5])/(60*e)
 err=float(np.max(abs(d-ref)));assert err<1e-7,(err,d,ref)
 out=dict(scope='degree-six remaining polynomial hidden gradient independent directional check',max_error=err,status='PASS')
 (Path(__file__).resolve().parent/'audit_rem_grad.json').write_text(json.dumps(out,indent=2));print(out)
