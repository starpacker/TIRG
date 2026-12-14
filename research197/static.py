from pathlib import Path
import numpy as np
z=np.load(Path(__file__).with_name('clocks.npy'))
N=len(z)
assert N==393216
bad=(z[:,0]>.004)|(z[:,1]>.004)|(z[:,2]>40)|(z[:,3]>10)
print(bad.sum())
assert bad.sum()<=10
for x,l,c in zip(z.T[:2],[.00084,.00070],[.014,.023]):
 t=np.maximum(x/l,1)
 y=np.minimum(l*(t-1-np.log(t)),c)
 print(l,y.mean(),-c*np.expm1((np.log1p(-y/c).sum()+np.log(.0005))/N),y.max())
