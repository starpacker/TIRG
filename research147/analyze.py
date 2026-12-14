import numpy as np
from pathlib import Path
from scipy.special import logsumexp
from numpy.polynomial import chebyshev as C
from numpy.polynomial.legendre import leggauss
here=Path(__file__).resolve().parent
def inputs(i):
 grid=np.loadtxt(here.parent/f'research146/grid{i}.txt')
 h=(grid[:,0]-grid[1:,0].mean())/.003
 data=np.load(here/f'piece{i}.npy').reshape(13,2,-1,2).transpose(0,1,3,2)
 check=data[:,:,:,0]+np.minimum(0,data[:,:,:,1:]).sum(-1)
 assert np.max(abs(logsumexp(check,axis=2)-np.log(2)-grid[:,2:3]-grid[:,3:5]))<1e-9
 return h,data.transpose(1,2,0,3)
def compute(h,v,sel,n=12):
 co=C.chebfit(h[sel],v[sel],len(h[sel])-1)
 err=abs(C.chebval(h,co).T-v)
 de=C.chebder(co)
 assert np.min(abs(de[0,1:])-abs(de[1:,1:]).sum(0))>.006
 cuts=[-1,1]
 for row in co[:,1:].T:
  if C.chebval(-1,row)*C.chebval(1,row)<0:
   z=[t.real for t in C.chebroots(row) if abs(t.imag)<1e-9 and -1<t.real<1]
   assert len(z)==1
   cuts+=z
 cuts=np.sort(cuts)
 t,l=leggauss(n)
 mid=(cuts[:-1]+cuts[1:])/2
 r=np.diff(cuts)/2
 a=(mid[:,None]+r[:,None]*t).ravel()
 val=C.chebval(a,co)
 y=val[0]+np.minimum(0,val[1:]).sum(0)
 return logsumexp(y,b=(r[:,None]*l).ravel()),[len(cuts)-2,err[:,0].max(),err[:,1:].max(),err.sum(1).max()]
def film(i):
 h,data=inputs(i)
 sets=[np.array([1,2,4,6,7,9,11,12]),np.arange(1,13)]
 block=[]
 for sel in sets:
  u=[compute(h,v,sel) for pair in data for v in pair]
  log=logsumexp(np.array([z for z,e in u]).reshape(2,2),axis=1)
  block.append([log[0]-log[1],*np.max([e for z,e in u],axis=0)])
 return np.array(block)
if __name__=='__main__':
 for i in range(8):
  if not (here/f'piece{i}.npy').exists():break
  print(i,film(i))

