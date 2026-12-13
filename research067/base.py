from pathlib import Path
from fractions import Fraction as F
import numpy as np
root=Path(__file__).resolve().parents[1]
def load(i):
 return {k:np.vectorize(F,otypes=[object])(v) for k,v in np.load(root/'research027'/('movie%d.npz'%i)).items() if k!='take'}
def coeff(z,j,rev):
 a=z['L'][j].copy()
 a[0,0]=F(0)
 if rev:
  a+=z['A'][j]
  a[1:,0]-=z['H'][j,1:]
  if j<111:a[0,1:]+=z['H'][j+1,1:]
  else:a[0,4]+=F(1,24)
  a=a.T.copy()
 assert abs(a[0,2]+250)<F('1e-10') and max(abs(a[:,3:]).ravel())<F('1e-10') and not a[1:,2].any()
 assert not a[:,5:].any() and not a[1:,3:].any() and not a[4:,1].any()
 b=a[:,1]
 c=a[:,0]+np.convolve(b,b)[:7]/1000
 return b,c
if __name__=='__main__':
 for i in range(8):
  z=load(i)
  take=np.load(root/'research027'/('movie%d.npz'%i))['take']
  vals=[coeff(z,j,d) for j in range(112) for d in range(1+int(take[j]))]
  p=np.array(vals,float)
  print(i,abs(p[:,1]).max(0),p[:,1,4].max(),abs(p[:,0]).max(0))
