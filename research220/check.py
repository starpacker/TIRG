from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
for f in ['raw','shear','aligned','center']:
 z=np.loadtxt(here/(f+'.txt'))
 if f=='raw':
  z=np.delete(z,1,axis=1)
 a=z.reshape(8,-1,3,12)
 for k in range(a.shape[1]):
  x=a[:,k,0]
  print(f,k,a[:,k,:,3].mean(0),np.isfinite(x[:,8::2]).any(1).sum())
  for l,n in enumerate([1,2,4]):
   ln=np.logaddexp.reduce(x[:,4:4+2*n].reshape(8,n,2),axis=1)
   assert abs(ln[:,0]-ln[:,1]-a[:,k,l,2]).max()<1e-10
