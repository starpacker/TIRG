from hits import bernoulli,np
from itertools import product
rng=np.random.default_rng(153)
p=rng.random((6,80))
y=rng.uniform(-1,1,p.shape)
x=rng.uniform(-1,1,80)
r=rng.random(80)
target=bernoulli(p,y,x,r)
v=np.zeros_like(target)
for mask in product((False,True),repeat=6):
 h=np.array(mask)
 w=np.where(h[:,None],p,1-p).prod(0)
 n=h.sum()
 if n==0:
  v[0]+=w
  v[3]+=w*x*x
 elif n==1:
  v[1]+=w
  v[4]+=w*(r*x*x+(1-r)*((x+y[h][0])/2)**2)
 else:
  z=y[h].mean(0)
  v[2]+=w*(2*x*z-(n*z*z-(y[h]**2).mean(0))/(n-1))
  v[5]+=w*r*(x-z)**2
np.testing.assert_allclose(v,target,atol=1e-13)
print('64 hit sets matched on 80 columns')
