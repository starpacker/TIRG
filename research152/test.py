from check import moments,polynomial,np,permutations
from itertools import combinations,product
def test():
 rng=np.random.default_rng(152)
 x=rng.uniform(-1,1,4)
 y=rng.uniform(-1,1,(6,4))
 b=rng.uniform(0,16,(6,4))
 E,F,G,H=moments(b,x,y)
 for r in range(1,7):
  vals=[]
  for a in combinations(range(6),r):
   t=b[list(a)].prod(0)
   v=y[list(a)]
   pair=np.mean([v[i]*v[j] for i,j in permutations(range(r),2)],0) if r>1 else 0*x
   vals.append([t,t*v.mean(0),t*pair,t*((v-x)**2).mean(0)])
  np.testing.assert_allclose(np.mean(vals,0),[E[r],F[r],G[r],H[r]],rtol=1e-11)
 print('all subset moments passed')
 for cap in (1,2,4,16):
  for _ in range(500):
   m=rng.dirichlet(np.ones(12)*.2).reshape(3,4)
   rho=rng.dirichlet(np.ones(3))
   w=m/rho[:,None]
   x=rng.uniform(-1,1,4)
   for i in range(3):
    z=m[i]/m[i].sum()
    b=np.minimum(cap,w[i]/w)
    A=rho@np.minimum(1,cap*w/w[i])
    g=(b*m).sum(0)
    C=g.sum()
    s=z@x
    J=g@x
    loss=(1-A)*z
    err=x[:,None]-x
    np.testing.assert_allclose(C*s-J,loss@err@g,atol=1e-13)
    for k in (1,2,3):
     p,q,r=polynomial(k)
     P=p@C**np.arange(k)
     assert (s-P*J)**2<=2*((1-C)**(2*k)*(z@x**2)+P**2*C*(loss@(err**2)@g))+1e-12
 print('18000 fixed-row residual tests passed')
if __name__=='__main__':test()
