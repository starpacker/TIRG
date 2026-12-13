from trial import *
from math import comb
def transform(R):
 return np.array([[sum(comb(j,k)*comb(i,k)*2**k*(-1)**(j-k)/comb(6,k) for k in range(min(i,j)+1))*R**j for j in range(7)] for i in range(7)])
L=transform(3);R=transform(.45)
def count(i):
 z=np.load(here/('movie%d.npz'%i))
 a=z['A'][~z['take']]
 b=np.zeros_like(a)
 for m in range(7):
  for n in range(7-m):
   for r in range(n+1):b[:,m+n-r,r]+=a[:,m,n]*comb(n,r)
 t=L@b@R.T
 x=np.linspace(-3,3,31)[:,None]
 v=np.linspace(-.45,.45,21)[None,:]
 vals=np.polynomial.polynomial.polygrid2d(x.ravel(),v.ravel(),b.transpose(1,2,0))
 hi=vals.max((1,2));lo=vals.min((1,2))
 return len(a),sum(t.max((1,2))>=0),sum((hi>0)&(lo<0)),sum(lo>=0),hi.max()
for i in range(128):print(i,*count(i))
