import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research220/run.py').read_text().split('records=[]')[0])
from numpy.polynomial import Chebyshev as Ch
def values(x,pr,t,c):
 a=x.copy()
 a[:,0,0,0]+=c
 w=pr.copy()
 w[:,0,0,0]+=c
 b,F,H=mix_front(a)
 m,G,J=mix_front(w)
 u=w-a[:-1]-d*b[:-1]
 v=a[:-1]-w-d*m
 A=H[:-1]-J+(dot(u,u)-dot(v,v))/(4*d)
 v[~t]=u[~t]
 return np.r_[A,-H[0]-dot(u,u).sum()/(4*d),g*dot(F[:64],u[:64]).sum()/2,g*dot(F[49:],v[48:]).sum()/2]
for k,(X,Z,U,film,S) in enumerate(paths):
 states,prop,flags=get(X,Z,U)
 for i in range(4):
  idx=k*4+i
  x=states[:,i]
  t=flags[:,i]
  b,F,H=mix_front(x)
  pr=x[:-1]+d*b[:-1]+prop[:,i]
  nodes=4*np.cos(np.pi*(np.arange(7)+.5)/7)
  vals=np.stack([values(x,pr,t,c) for c in nodes])
  co=np.polynomial.chebyshev.chebfit(nodes/4,vals,6)
  for c in (0.,-.221,1.334):
   assert np.max(abs(np.polynomial.chebyshev.chebval(c/4,co)-values(x,pr,t,c)))<1e-8
  B=g*g*d*np.array([dot(F[:64],F[:64]).sum(),dot(F[49:],F[49:]).sum()])/4
  r=values(x,pr,t,0)
  assert np.max(abs(r[-2:]-g*anchor['stats'][idx,::2]))<1e-9
  np.savez(here/f'fiber{idx}.npz',co=co,t=t,B=B)
  print(idx,(~t).sum(),flush=True)
