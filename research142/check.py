import numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
def one(i,k,delta):
 s,h,w,l,m=np.loadtxt(here/f'film{i}_{k}.txt').T
 a=np.loadtxt(here/f'margin{i}_{k}.txt')
 sign=np.where(a[:,:1]>0,abs(a[:,1:]),-a[:,1:])
 with np.errstate(divide='ignore'):
  ref=np.where(a[:,:1]>0,np.minimum(a[:,1:],0),np.log(-np.expm1(np.minimum(a[:,1:],0))))
 assert np.allclose(h,ref.sum(0))
 r=np.clip(sign/delta,0.,1.)
 v=np.prod((r*r*(3-2*r)),axis=0)
 move=.999*v[0]*v[1:]
 raw=np.exp(s[1:3]*l[0]-m[0])
 val=np.mean(move[:2]*np.exp(h[1:3]-h[0]+w[1:3])+(1-move[2:])*raw)
 return raw.mean(),val,move.min()
for d in [1e-6,1e-5,1e-4,3e-4,.001,.003,.01,.03,1]:
 rows=[]
 for i in range(8):
  p,a,x=one(i,0,d)
  q,b,y=one(i,1,d)
  t=np.log(a/b)
  rows.append([min(x,y),(a-b)*t/(p+q)])
 np.savetxt(here/f'd{d}.txt',rows)
 print(d,*np.mean(rows,axis=0),max(v[1] for v in rows))
