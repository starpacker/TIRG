import numpy as np
from itertools import product
from math import factorial as f,comb
from numpy.polynomial.hermite_e import hermegauss,hermevander
n=11
t=2*np.pi*np.arange(n)/n
U=np.stack([t*0+1,np.sqrt(2)*np.cos(t),np.sqrt(2)*np.sin(t)],axis=1)/np.sqrt(3)
C=U@U.T
P=3*C/n
z,w=hermegauss(6)
ix=np.array(list(product(range(6),repeat=3)))
wt=np.prod(w[ix]/np.sqrt(2*np.pi),axis=1)
H=hermevander(z[ix]@U.T,3)
for i,j in product(range(1,4),range(1,3)):
 a=1+np.sin(i*t)
 b=.1+np.cos(j*t)
 V=np.mean((H[:,:,i]*a)*((H[:,:,j]*b)@P),axis=1)
 mu=0
 var=0
 for k in range(min(i,j)+1):
  l=i+j-2*k
  s=comb(i,k)*comb(j,k)*f(k)
  if l==0:mu=s*np.mean(a*((P*C**k)@b))
  else:var+=s*s*f(l)*np.sqrt(np.mean(a**4)*np.mean(b**4))/3
 actual=wt@((V-mu)**2)
 print(i,j,mu,wt@V,actual,var)
 assert abs(mu-wt@V)<1e-12 and actual<=var
p=np.loadtxt('research037/residual.csv',delimiter=',')
q=np.loadtxt('research036/wick.csv',delimiter=',')
assert (p[:,:3]==q[:,:3]).all()
print('improved',sum(p[:,-1]<q[:,-1]),'total',len(p))
