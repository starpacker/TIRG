"""Four-step real MH conditional observation mixture. Deterministic fixtures only.
No physical trajectory acquisition, no estimated population KL.
"""
import numpy as np
from itertools import product
from mh_local_affine_check import model,wave,idx,K,h,state,logq
from mh_all_hidden_nonlinear_transport import cameras
from mh_bridge_shape_descriptor import ebasis
noise={9:.0007476619160650642,18:.00043839161449976796,45:.0002236587457687685}
flags=list(product([0,1],repeat=4))
def white(x,camera):
    keys=[(1,0,0),(-1,-1,0),(1,2,0)if camera=='A'else(2,1,0)]
    return np.array([v for k in keys for v in [np.sqrt(2)*x[idx[k]].real/np.sqrt(noise[int(K[idx[k]])]),np.sqrt(2)*x[idx[k]].imag/np.sqrt(noise[int(K[idx[k]])])]])
def obs_mixture(x,eps,sgn,camera):
    nodes=[(x,1.)]
    for e in eps:
        nex=[]
        for z,w in nodes:
            V,G,F=model(z);y=z+h*(-G+sgn*F)+np.sqrt(2*h)*e
            U,H,_=model(y);L=V-U+logq(y-h*H,z)-logq(z-h*G,y)
            a=np.exp(min(0.,L));r=-np.expm1(min(0.,L))
            nex.extend([(z,w*r),(y,w*a)])
        nodes=nex
    u=np.array([white(z,camera)for z,w in nodes]);p=np.array([w for z,w in nodes])
    assert abs(p.sum()-1)<1e-13
    return p,u
def transport(p,u,q,v):
    # Exact finite-dimensional transport optimization (fixture floating diagnostic).
    n=len(p);m=len(q)
    c=.5*((u[:,None]-v[None])**2).sum(-1)
    # Numerical LP tolerances can ignore very small branch weights. Upper
    # instead use explicit feasible greedy coupling, no optimizer dependence.
    rr=p.copy();ss=q.copy();val=0.
    for i,j in sorted(product(range(n),range(m)),key=lambda ij:c[ij]):
        z=min(rr[i],ss[j]);rr[i]-=z;ss[j]-=z;val+=z*c[i,j]
    assert max(np.max(abs(rr)),np.max(abs(ss)))<1e-12
    return val
def fisher(p,u,q,v,t):
    s=np.r_[p,-q].astype(np.longdouble);a=np.r_[u,v].astype(np.longdouble)
    w=np.r_[t*p,(1-t)*q].astype(np.longdouble);m=w@a;d=a-m
    var=w@np.sum(d*d,axis=1);k=d@d.T
    if np.max(k)+var/2>40:return np.inf
    # expm1 drops constant kernel (signed weights sum zero).
    val=np.exp(var/2)*(s@np.expm1(k)@s)
    return max(0.,float(val))
def price(p,u,q,v,n=16):
    vals=np.array([fisher(p,u,q,v,t)for t in np.linspace(0,1,n+1)])
    if not np.isfinite(vals).all():return transport(p,u,q,v)
    # integral of (1-t) times linearly interpolated convex true Fisher.
    a=1/n;ts=np.arange(n)*a
    upper=np.dot(a*(1-ts)/2-a*a/6,vals[:-1])+np.dot(a*(1-ts)/2-a*a/3,vals[1:])
    return min(upper,transport(p,u,q,v))
def grouped(p,u,q,v,k):
    total=0.;b=2**(4-k)
    for i in range(0,16,b):
        P=p[i:i+b].sum();Q=q[i:i+b].sum()
        if P==0:continue
        if Q==0:return np.inf
        total+=P*np.log(P/Q)+P*price(p[i:i+b]/P,u[i:i+b],q[i:i+b]/Q,v[i:i+b])
    return total
def main():
    # Deterministic algebra fixtures, not probability samples.
    for cam in ('A','B'):
      H=cameras(cam)
      for amp in (2.,6.,12.):
       x=state(amp,.41);z=x.copy();z[H]+=state(.12,.8)[H]
       for eamp in (.25,1.):
        eps=[state(eamp*6,.13+i*.71)for i in range(4)]
        p,u=obs_mixture(x,eps,1,cam);q,v=obs_mixture(z,eps,0,cam)
        costs=[grouped(p,u,q,v,k)for k in range(5)]
        shift=transport(p,u,q,v)
        # Check identical law zero and normalized signed measure.
        assert price(p,u,p,u)<1e-20
        print(cam,amp,eamp,'all-reject',p[0],q[0],'all-accept',p[-1],q[-1],
              'greedy W2',shift,'prefix group prices',costs,'best',min(costs))
def sign_mix():
    # In the actual A filter the posterior sign is exactly fair for every
    # history; here the locations are only deterministic test inputs.
    for amp in (2.,6.,12.):
      z=state(amp,.41);H=cameras('A');d=state(.12,.8)*H
      eps=[state(6.,.13+i*.71)for i in range(4)]
      q,v=obs_mixture(z,eps,0,'A')
      p,u=obs_mixture(z+d,eps,1,'A')
      r,w=obs_mixture(z-d,eps,-1,'A')
      plain=(price(p,u,q,v)+price(r,w,q,v))/2
      mix=price(np.r_[p,r]/2,np.r_[u,w],q,v)
      print('A sign-mixture',amp,'separate upper',plain,'joint upper',min(plain,mix),'raw joint',mix)
if __name__=='__main__':main();sign_mix()

