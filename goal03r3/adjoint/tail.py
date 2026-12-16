from line import *
from scipy.special import ndtr,ndtri,betaincinv
import itertools
U=np.sum(1/q)**.5
P=np.sum(1/q**2)**.5
L=np.max(((1-a)/h-K-1)/np.sqrt(q))
ranks=np.array([1,2,4,8,16,32,64,128])
den=1.273
N=2**23
order=np.arange(29)
xs=[.75,1.,1.25,1.5,1.75,1.875,2.,2.125,2.25,2.375,2.5,2.625,2.75]
ts=np.arange(.125,5.51,.125)
grids=np.array([(t,b) for t,b in itertools.product(ts,xs) if 0.38<=t/b<=2.25 and abs(.3*t+1.28-b)<=.625])
caps=np.array([.04,.0018])
def evalgrid(co,meta,sn,grids=grids):
 # sqrt polynomial data shape n,parity,branch,k
 n=len(co)
 t,b=grids.T
 r=t[None,:]
 w0,dm,_,s=meta[:,:4].T
 assert np.all(w0>1e-300)
 dm=dm+1e-8; s=s+1e-8; sn=sn+1e-8
 xx2=np.sqrt(24*(sn*.5-np.log(w0)))[:,None]
 A=L+U*xx2/2
 B=U*np.sqrt(P*xx2)/2
 C=U*P/6
 def D(r):return np.sqrt(.0005)*(dm[:,None]+r*(A+r*(B+r*C)))
 W=np.exp(np.minimum(1.5,np.log(w0)[:,None]+s[:,None]*r+r**2/4))/den
 T=0.
 for k in range(8):
  m=D(r*(k+1)/8)
  T=np.maximum(T,np.sqrt(r*r+2*r*np.sqrt(1-(k/8)**2)*m+m*m))
 m=D(r)
 l=.5*m*(m+np.sqrt(m*m+4))
 R=(1+l)*np.exp(m*m/l)
 z=T[:,None,None,:]/b
 c=np.sqrt(co)*(1+1e-8)+2e-11*.35**order+1e-20
 y=0
 for k in reversed(range(29)):y=y*z+c[:,:,:,k,None]
 num=np.max(y,axis=2)**2*W[:,None,:]
 return np.maximum(0,num*(1+1e-7)+1e-14-caps[None,:,None]*(1-1e-7)/R[:,None,:])
