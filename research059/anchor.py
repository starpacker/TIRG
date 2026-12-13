from pathlib import Path
import numpy as np,runpy
here=Path(__file__).resolve().parent
z=runpy.run_path(str(here.parent/'research020/reflect.py'))
from parity_reference import mix_front,dot,d
from posterior_smoothing import ix
q=np.array([10,19,46])
def obs(x,n):
 # Linear Gaussian proxy only, no replacement of physical kernel
 a=(1-d*q)**n
 w=x[(slice(None),*ix)]*(a*np.sqrt(q))
 r=1+(q*z['v']+2*d*q*(1-a*a)/(1-(1-d*q)**2))/2
 y=w/r
 return np.exp(2-(abs(w)**2/r).sum(-1)/2)*(y[:,0]*y[:,2]*y[:,1].conj()**2).real/(2*r.prod())
out=[]
for k,(X,Z,U,film,S) in enumerate(z['paths']):
 sig=np.array([[-1.],[1.]])
 p=np.ones((2,4))
 source=0;raw=0;res=0
 V=0
 logs=[]
 for j in range(64):
  b,F,H=mix_front(X)
  y=X+d*b+np.sqrt(2*d)*Z[j]
  m,_,J=mix_front(y)
  take=U[j]<np.minimum(0,H-J+(dot(y-X-d*b,y-X-d*b)-dot(X-y-d*m,X-y-d*m))/(4*d))
  Y=np.where(take[:,None,None,None],y,X)
  score=.01*dot(F,y-X-d*b)
  L=1e-7*dot(F,F)
  w=np.exp(sig*score-L)
  h=j+1
  logs.append(np.log(w))
  if j==0:
   for t in range(48,64):
    V+=(obs(Y,t)-obs(X,t))*(w-1)
  p*=w
  if h in (48,64):
   sign=1 if h==64 else -1
   raw+=sign*p*obs(Y,0)
  X=Y
 # telescoping on suffix weights, conditional likelihood projection
 logs=np.array(logs)
 for t in range(48,64):
  both=np.exp(logs[63-t:].sum(0))
  suffix=np.exp(logs[64-t:].sum(0))
  source+=(both-suffix)*obs(X,0)
 assert np.max(abs(source-(p-np.exp(logs[16:].sum(0)))*obs(X,0)))<1e-12
 assert np.max(abs(p.mean(0)-np.exp(-.0002*S[1])*np.cosh(.02*S[0])))<1e-12
 for i in range(4):
  out.append([4*k+i,raw[:,i].mean()/2,source[:,i].mean()/2,V[:,i].mean()/2])
print(np.array(out))
np.savetxt(here/'anchor.csv',out,delimiter=',')
