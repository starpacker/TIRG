from fractions import Fraction as F
import numpy as np
h=F('.001')
coef=h*(2*h)**3/144
# Gaussian density <= .4, six intervals length 2
for K in range(1,10000):
 if (F('4.8')**6/coef)<K**6:break
print(coef,K)
# t=r^(6/7)/K^(6/7); P(A<0)<=K t^(1/6)+2r/t
print(float(3*K**(6/7)))
assert 3**7*K**6<902**7
a=np.loadtxt('research037/residual.csv',delimiter=',')
b=np.loadtxt('research033/rows.csv',delimiter=',')
def w(i,j,s,k):
 x=b[(b[:,0]==i)&(b[:,1]==j)&(b[:,2]==s)&(b[:,3]==k)]
 assert len(x)==1
 return x[0,7]
rows=[]
for v in a:
 i,j,s=v[:3]
 m,r,t,old=v[-4:]
 B=14+max(w(i,j,s,0),w(i,j,s,1))/2000
 poly=.5*m*m+(1+B)*(1804**.5*m)**(14/13)
 # If rejection gap <= m, and both rates >= z, worst direction is larger to smaller
 z=min(r,t)
 u=m/z
 exact=.5*m*m+z*((1+u)*np.log1p(u)-u)
 rows.append([i,j,s,old,poly,exact])
rows=np.array(rows)
np.savetxt('research038/results.csv',rows,delimiter=',')
print('min median max',np.quantile(rows[:,3:],[0,.5,1],axis=0))
assert np.all(rows[:,5]<rows[:,3])
for i in range(8):print(i,*[sum(rows[(rows[:,0]==i)&(rows[:,2]==s),-1]) for s in [-1,1]])
