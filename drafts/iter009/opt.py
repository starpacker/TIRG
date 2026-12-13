import numpy as np
m=.001883;v=2.574e-7
V=0;a=[]
for j in range(64):
 X=2*j*m
 inc=2*(m*X+(v*max(6*V-X*X,0))**.5+m*m+v)
 a.append(inc);V+=inc
def opt(a,n=48,t=16):
 from scipy.optimize import minimize_scalar
 z=np.r_[a[:n],sum(a[n:])]
 x=np.linspace(0,1,10001)
 W=np.vstack([(1-x**t)*(1-x*x)*x**(2*i)/2 for i in reversed(range(n))]+[(1+x**t)/2])
 q=np.ones(x.size)/x.size
 for i in range(500):
  y=W@q
  F=np.sqrt(z/y)@W
  j=np.argmax(F);b=sum(np.sqrt(z*y))
  if max(F)-b<1e-9:break
  def f(p):return -sum(np.sqrt(z*(y*(1-p)+p*W[:,j])))
  p=minimize_scalar(f,bounds=(0,.9999999),method='bounded').x
  q*=1-p;q[j]+=p
 print('V',sum(z),'objective',b,'dual',max(F),'cap',2*b*max(F),'active',list(zip(x[q>.03],q[q>.03])))
 return np.sqrt(z/y)
if __name__=='__main__':np.savetxt('test.txt',opt(a))
