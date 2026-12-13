from pathlib import Path
import sys,numpy as np
from scipy.special import logsumexp
from numpy.polynomial.hermite_e import hermegauss
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'research065'))
from affine import forms,statevec
from run import evaluate
def basis(i,kind):
 state=np.load(here.parent/'research065/states.npy')[i]
 p=dict(np.load(here.parent/'research027'/('movie%d.npz'%i)))
 c,V=map(np.array,forms(p))
 scale=np.r_[.6,np.full(112,np.sqrt(.002))]
 z=np.r_[state[0,0],state[:,1]-state[:,0]]/scale
 if kind=='unit':
  t=p['take']
  V=np.stack([np.r_[0,np.arange(112)<64],np.r_[0,(np.arange(112)>=48)*(1-2*t)]])
 V=V*scale
 u,v=np.linalg.qr(V.T)[0].T
 dirs=np.stack([u,v])
 return p,(z-z@dirs.T@dirs)*scale,dirs*scale,z@dirs.T
def integral(i,n,kind='grad',box=None):
 p,b,V,orig=basis(i,kind)
 if box is None:
  x,w=hermegauss(n)
  w=w*np.exp(x*x/2)
 else:
  x,w=np.polynomial.legendre.leggauss(n)
  x*=box;w*=box
 z=np.array(np.meshgrid(x,x)).reshape(2,-1).T
 w=np.outer(w,w).ravel()
 vals=[]
 for l in range(0,len(z),256):
  X,Y=statevec(b+z[l:l+256]@V,p['take'])
  vals.append(evaluate(p,X,Y))
 R,P,Q=np.concatenate(vals).T
 m=R+np.log(w)
 f=logsumexp(m+P)
 r=logsumexp(m+Q)
 return np.tanh((f-r)/2)
if __name__=='__main__':
 for kind in ['grad','unit']:
  rows=[]
  for i in range(8):
   a=[integral(i,n,kind) for n in [8,16,32,48]]
   rows.append(a)
   print(kind,i,*a,flush=True)
  np.savetxt(here/(kind+'.csv'),rows,delimiter=',')
