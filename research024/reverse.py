# Independent backwards reconstruction. Evaluate drift directly at absolute grid values.
from pathlib import Path
import numpy as np,runpy
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
ctx=runpy.run_path(str(here.parent/'research020/reflect.py'))
from parity_reference import d,mix_front,dot,ifft,fft,freq
from posterior_smoothing import N,T,B,ix,FR
def grid(x):
 u=x[0,0,0,0].real
 if abs(u)>3:return np.array([u])
 return np.arange(-60,60)*.05+u%.05
def scores(x,ys,u,v):
 z=np.broadcast_to(x,(len(u),*x.shape[1:])).copy()
 z[:,0,0,0]=u
 # Gradient field is independent of the constant component
 F=mix_front(x)[1]
 phi=ifft(z)
 H=.5*dot(z,z*freq)+np.mean(phi**4,axis=(1,2,3))/24
 res=ys-z+d*(freq*z+fft(phi**3/6))
 r=res[:,0,0,0].real.copy()-ys[0,0,0,0].real
 res[:,0,0,0]=0
 q=-(dot(res,res)[:,None]+(r[:,None]+v)**2)/(4*d)
 s=.01*(dot(res,F)[:,None]+(r[:,None]+v)*F[0,0,0,0].real)
 w=.0001*d*dot(F,F)[0]
 return q,s,w,H
def reverse(path,i):
 start,Z,U,film,S=path
 x=start[i:i+1]
 chain=[]
 for j in range(N):
  if j in FR:assert np.max(abs(x[(slice(None),*ix)]-film[i,int((j-B)/4)]))<1e-11
  b,f,H=mix_front(x)
  y=x+d*b+np.sqrt(2*d)*Z[j,i:i+1]
  c,_,G=mix_front(y)
  a=H-G+dot(Z[j,i:i+1],Z[j,i:i+1])/2-dot(x-y-d*c,x-y-d*c)/(4*d)
  take=U[j,i]<a[0]
  chain.append((x,y,take))
  if take:x=y
 mass=np.zeros(4)
 for j in range(N-1,-1,-1):
  x,y,take=chain[j]
  u=grid(x);v=grid(y)
  f,s,L,H=scores(x,y,u,v)
  r,t,M,G=scores(y,x,v,u)
  if j==N-1:
   init=G if take else H
   a=np.tile(-init,(4,1))
  if take:
   base=np.minimum(r.T,G[None,:]-H[:,None]+f)
  else:
   # self loop starts and ends at x, integrate out proposal y
   with np.errstate(divide='ignore'):
    base=f+np.log1p(-np.exp(np.minimum(0,H[:,None]-G[None,:]+r.T-f)))
   t=s.T;M=L
  out=[]
  for k in range(4):
   op=base
   if k<2 and j<T:op=op+(-1)**k*s-L
   if k>=2 and j>=B:op=op+(-1)**k*t.T-M
   b=logsumexp(op+a[k][None,:],axis=1) if take else logsumexp(op,axis=1)+a[k]
   c=logsumexp(b)
   mass[k]+=c
   out.append(b-c)
  a=np.array(out)
 return np.tanh((logsumexp(mass[:2])-logsumexp(mass[2:]))/2)
vals=[float(s.split()[-2]) for s in (here/'transfer.txt').read_text(encoding='utf-16').splitlines() if s.startswith('film ')]
for k in range(8):
 v=reverse(ctx['paths'][k//4],k%4)
 print('backwards',k,v,abs(v-vals[k]),flush=True)
 assert abs(v-vals[k])<1e-10
