from channels import expansion,ou_current,here6,root,rows
import numpy as np
def read(name):
 return np.load(here6/(name+'.npy'))
slope=np.load(root/'goal03r5/slope5.npy')
for key in ('joint0','joint1'):
 a=read(key)
 assert a.shape==(625,3,3)
 np.testing.assert_allclose(a[:,2],slope,rtol=0,atol=1e-14)
f=read('flux')
np.testing.assert_allclose(f,-f[::-1,::-1],atol=1e-15,rtol=0)
d=expansion(ou_current,True,10)
r=np.load(root/'goal03r5/weights.npz')['stationary'][:,0]*.0004
err=abs(d.sum(0)[:,0]-(r-r[::-1])).max()
print('OU check',err)
assert err<1e-17
parts=np.concatenate([read('channels'),read('uncontracted')])
assert parts.shape==(5,625,3)
np.testing.assert_allclose(parts,-parts[:,::-1],atol=2e-17,rtol=0)
b=np.stack([w@parts.sum(0)/2 for name,w in rows() if name in ['W1','W2']],axis=1)
delta=np.load(here6/'pair.npz')['center']-b
print('analytic minus integral',delta)
assert abs(delta[[0,2]]).max()<1e-14
assert abs(delta[1]).min()>4e-10
np.testing.assert_allclose(b[2]-b[0],np.load(here6/'joint8.npz')['y'],rtol=1e-7,atol=1e-16)
