"""Static Gibbs diagnostic of the phase-sensitive B edge. No dynamic samples."""
import sys,os
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'goal03r15'))
from probe import geometry,L,K
import numpy as np
from scipy import fft
wave=np.array(list(K))
k=np.array(list(K.values()))
q=k+2.670105867352688
ii=(wave%16)@np.array([256,16,1])
v,tau,labels=geometry(L[3])
indices=np.array([list(K).index(tuple(t)) for t in v])
abc=indices[labels]
abc=np.take_along_axis(abc,k[abc].argsort(axis=1),axis=1)
assert (k[abc]==np.array([9,18,45])).all()
def space(x):
 z=np.zeros((len(x),16**3),complex)
 z[:,ii]=x
 return fft.ifftn(z.reshape(-1,16,16,16),axes=(1,2,3),norm='forward').real
def spec(x):return fft.fftn(x,axes=(1,2,3),norm='forward').reshape(len(x),-1)[:,ii]
def sample(rng,m):
 z=rng.normal(size=(m,123))
 z[:,61]*=np.sqrt(2)
 x=np.column_stack((z[:,:61]+1j*z[:,62:],z[:,61],z[:,:61][:,::-1]-1j*z[:,62:][:,::-1]))/np.sqrt(2*q)
 y=space(x)
 y2=y*y
 S=y2.mean((1,2,3))
 U=(y2*y2).mean((1,2,3))
 w=np.exp(.5*(q[61]-1)*S-U/24)
 f=.01*(2*spec(y*space(k*x))-k*spec(y2))
 c=-spec(y2*y)/6
 b=c-x*(k+1)
 A=x[:,abc]
 pair=np.roll(A,1,axis=2)*np.roll(A,-1,axis=2)
 def V(u):return (u[:,abc]*pair).real.mean(1)
 # second-order Euler frozen proposals, no gating; no new trajectories
 h=.001
 def W(u):
  out=x+h*u
  two=out[:,abc]
  return ((two*pair-A*np.roll(two,1,axis=2)*np.roll(two,-1,axis=2)).real.mean(1))/h
 return np.column_stack([w,V(b),V(f),(W(b+f)+W(b-f))/2,(W(b+f)-W(b-f))/2,V(x)[:,0],x[:,61].real,S,U])
def report(y):
 from scipy.optimize import minimize
 w=y[:,0]/sum(y[:,0])
 for j in (1,7):
  X=y[:,j:j+6]
  C=X.T@(w[:,None]*X)
  m=w@X[:,3:]
  F=C[3:,3:]-np.outer(m,m)
  B=C[:3,:3]
  print('offset',j,'mean',m,'sd odd',np.sqrt(B.diagonal()),'sd even',np.sqrt(F.diagonal()))
  for v,u in [(.5,.18),(.47,.15),(.38,.12),(.30,.10),(.2,.05)]:
   # maximize center minus the combined L2 cost at unit center
   def f(x):
    a=x@m
    return (v*np.sqrt(x@B@x)+u*np.sqrt(x@F@x))/max(1e-9,a)
   x=np.linalg.solve(B,m)
   x=x/np.linalg.norm(x)
   res=minimize(f,x,method='BFGS')
   x=res.x/np.max(abs(res.x))
   print(v,u,'x',np.round(x,6),'center',x@m,'relative price',round(f(x),5),'split',v*np.sqrt(x@B@x),u*np.sqrt(x@F@x))
if __name__=='__main__':
 rng=np.random.default_rng(17530827)
 y=np.vstack([sample(rng,128) for i in range(int(sys.argv[1]))])
 np.savez(root/'static.npz',raw=y)
 report(y)
