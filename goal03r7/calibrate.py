"""Compare independent Gaussian response trees with the stencil and interacting arrays."""
from stencil import rows,here,root,h,g
import sys
sys.path.insert(0,str(root/'goal03r5'))
from trees import calc
import numpy as np
from functools import reduce
from math import prod
q=2.670105867352688+np.array([9,18,45])
f=np.array([27,18,-9])
var=np.load(root/'out/steady/anchor.npz')['var']
times=np.indices((5,)*3).reshape(3,-1).T
def triad(t,burn):
 # Exact first perturbative coefficient times g at the specified spacing t
 # for equilibrium OU inputs plus a driven window starting at -burn.
 out=np.zeros(len(times))
 for i in range(3):
  j,k=(i+1)%3,(i+2)%3
  a,b,c=(times[:,r]*t for r in (i,j,k))
  tail=2*g*f[i]/(q[j]*q[k])
  y=np.zeros_like(a)
  if burn is None:y+=np.exp(-q[i]*a-q[j]*b-q[k]*c)/sum(q)
  else:y+=np.exp(-q[i]*a-q[j]*b-q[k]*c)*(-np.expm1(-sum(q)*burn))/sum(q)
  for step in range(4):
   u=t*step
   z=np.exp(-q[i]*(a-u)-q[j]*abs(b-u)-q[k]*abs(c-u))
   rate=q[i]+q[j]*np.sign(b-u-t/2)+q[k]*np.sign(c-u-t/2)
   y+=(a>u)*z*np.expm1(rate*t)/rate
  out+=tail*y
 return out
def test():
 T=triad(h,None)
 D=triad(h,0)
 A=g*g*calc(q[0]-9,True)[0].ravel()
 C=[np.exp(-r*h*abs(np.subtract.outer(np.arange(5),np.arange(5))))/r+v*np.eye(5) for r,v in zip(q,var)]
 cov=reduce(np.kron,C)
 covA=reduce(np.kron,[C[i] for i in (0,2,1,1)])
 old=root/'goal03r6'
 for name,v in rows():
  if name=='hidden':
   w=(v+v.reshape((5,)*4).swapaxes(2,3).ravel())/2
   target=-.72*T[0]*h**2
   y=w@A
   variance=w@covA@w
   print('A OU target, response, ratio, sd, proxy',target,y,y/target,np.sqrt(variance),2*y*y/variance)
   for key in ['joint0','joint1','flux','channels']:
    a=np.load(old/(key+'.npy'))
    if key.startswith('joint'):a=a[:,:2].sum(1)
    elif key=='flux':a=a.sum(1)/2
    else:a=(a.sum(0)+np.load(old/'uncontracted.npy').sum(0))/2
    z=w@a
    print(key,'raw',z,'paired',z[2]-z[0])
   print('A projected target',-.72*h*h*np.load(here/'b2.npz')['triad'][2])
   continue
  i=int(name[-1])
  amp=.08*[-27,36,-9][i]
  n=2 if name.startswith('power') else 3
  lead=amp/q[i] if n==2 else 2*amp
  variance=v@cov@v/2
  y=v@T
  drift=v@(D-T)
  print(name,'OU target, response, ratio, startup delta, sd, proxy',lead*h**n,y,y/(lead*h**n),drift,np.sqrt(variance),2*y*y/variance)
  for burn in [None,0]:
   errors=[abs(v@triad(t,burn)/t**n-lead) for t in (h,h/2,h/4,h/8)]
   print('scaled errors',burn,errors)
   assert errors[-1]<errors[-2]*.4
   assert errors[-1]<.004*abs(lead)
if __name__=='__main__':test()
