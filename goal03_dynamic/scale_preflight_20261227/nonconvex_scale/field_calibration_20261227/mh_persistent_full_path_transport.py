"""Full 64-step latent-sign common transformed history. Deterministic fixture
only, not simulation. No new acquisition. Fourier kernel exact identities.
"""
import numpy as np
from itertools import product
W=np.array([k for k in product(range(-3,4),repeat=3)if np.dot(k,k)<=9])
K=9*(W*W).sum(1);Q=1+K;ix={tuple(k):i for i,k in enumerate(W)}
h=.001;n=13;N=n**3;cells=tuple(W[:,i]%n for i in range(3));assert len(W)==123
def field(x):
 a=np.zeros((n,n,n),complex);a[cells]=x
 return (np.fft.ifftn(a)*N).real
def proj(x):return (np.fft.fftn(x)/N)[cells]
def model(x):
 y=field(x);Ns=proj(y**3)/6;G=Q*x+Ns
 f=.02*proj(sum(field(3j*W[:,i]*x)**2 for i in range(3)))
 U=.5*np.sum(Q*abs(x)**2)+np.mean(y**4)/24
 return G,f,U
def derf(x,v):
 return .04*proj(sum(field(3j*W[:,i]*x)*field(3j*W[:,i]*v)for i in range(3)))
def mask(cam):
 V=[(1,0,0),(-1,-1,0),(1,2,0)if cam=='A'else(2,1,0)]
 V=set(V+[tuple(-k for k in a)for a in V])
 return np.array([tuple(w)not in V for w in W])
def clip(v,r):
 q=np.linalg.norm(v);return v*min(1.,r/max(q,1e-300))
def update(z,c,s,H):
 x=z+c;G,f,_=model(x);Gz,_,_=model(z)
 # Mathematical transport cap only; physical proposal retains actual f and G.
 raw=c-h*H*(G-Gz)+h*s*H*clip(f,7.5)
 cc=H*clip(raw,.48)
 drift=s*f-(G-Gz)-(cc-c)/h
 return cc,drift
def logq(m,y):return -np.sum(abs(y-m)**2)/(4*h)
def logK(x,y,s):
 G,f,U=model(x);H,_,V=model(y)
 gate=U-V+logq(y-h*H,x)-logq(x-h*G,y)
 return logq(x-h*G+h*s*f,y)+min(0.,gate)
def transformed(z,w,c,s,H):
 cc,d=update(z,c,s,H);Gz,_,_=model(z);x=z+c;y=w+cc
 Gx,fx,U=model(x);Gy,_,V=model(y)
 L=U-V+logq(y-h*Gy,x)-logq(x-h*Gx,y)
 return logq(z-h*Gz+h*d,w)+min(0.,L)
def state(scale,phase):
 a=np.zeros(123,complex);a[ix[(0,0,0)]]=scale*.12
 for j,k in enumerate(W):
  if j<=61:continue
  amp=scale*(.03+.003*(j%5))/np.sqrt(Q[j])
  a[j]=amp*np.exp(1j*(phase+.47*j));a[ix[tuple(-k)]]=a[j].conjugate()
 return a
for cam in ('A','B'):
 H=mask(cam);assert H.sum()==117
 for a in (2.,8.,16.):
  # Chosen candidate path with manual hold flags, not draws from physics.
  Z=np.array([state(a*(1+.05*np.sin(i*.17)),.2+.03*i)for i in range(65)])
  for i in [4,7,20,31,48,57]:Z[i]=Z[i-1]
  c1=np.zeros(123,complex);c2=c1.copy();errs=[];rmax=0.;smax=0.;emax=0.;omax=0.;umax=0.;vmax=0.;hidden=0.;Vcap=0.
  for i in range(64):
   z,w=Z[i:i+2]
   if np.array_equal(z,w):continue
   n1,d1=update(z,c1,1,H);n2,d2=update(z,c2,-1,H)
   for c,cc,d,s in ((c1,n1,d1,1),(c2,n2,d2,-1)):
    x=z+c;y=w+cc
    assert np.array_equal(x[~H],z[~H]) and np.array_equal(y[~H],w[~H])
    errs.append(abs(transformed(z,w,c,s,H)-logK(x,y,s)))
    Vcap=max(Vcap,np.sum(Q*abs(x)**2))
    rmax=max(rmax,np.linalg.norm(cc));hidden=max(hidden,np.linalg.norm(H*d))
   u=(c1+c2)/2;v=(c1-c2)/2;w0=z+u
   Gz,_,_=model(z);Gw,fw,_=model(w0);_,fv,_=model(v)
   E=proj(field(w0)*field(v)**2)/2;O=proj(field(w0)**2*field(v))/2+proj(field(v)**3)/6
   dp=derf(w0,v)
   ue=u-h*H*(Gw-Gz+E)+h*H*dp
   vo=v-h*H*(Q*v+O)+h*H*(fw+fv)
   # On these bounded fixtures force and memory caps are inactive.
   assert max(np.linalg.norm(ue-(n1+n2)/2),np.linalg.norm(vo-(n1-n2)/2))<5e-12
   ve=(~H)*(dp-Gw+Gz-E);vv=(~H)*(fw+fv-Q*v-O)
   assert max(np.linalg.norm(ve-(d1+d2)/2),np.linalg.norm(vv-(d1-d2)/2))<5e-12
   emax=max(emax,np.linalg.norm(ve));omax=max(omax,np.linalg.norm(vv))
   umax=max(umax,np.linalg.norm(ue));vmax=max(vmax,np.linalg.norm(vo))
   c1,c2=n1,n2
  assert max(errs)<3e-10 and hidden<1e-11
  print(cam,a,'max shift',rmax,'even/odd memory',umax,vmax,'even/odd visible drift',emax,omax,'hidden drift mismatch',hidden,'Q energy',Vcap,'density identity error',max(errs))
