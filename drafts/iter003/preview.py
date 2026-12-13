import numpy as np, json
from scipy.special import logsumexp,i0e
def weights(x):
 a,b,c,d=x[1][6:13:2]
 l=np.log(np.cosh(.02*a))-.0002*b
 m=np.log(np.cosh(.02*c))-.0002*d
 return np.logaddexp(l,m),np.tanh((l-m)/2)
def coeff(y,s,x):
 z=np.array(x[0])@[1,1j]
 c=2*(y.conj()*z).sum(0)/s
 return -np.sum((abs(z)**2+abs(y)**2)/s)+weights(x)[0],c
def integrate(t,n=8192):
 a,c=t
 w=np.exp(2j*np.pi*np.arange(n)/n)
 r=abs(c[0]/w+c[1]+c[2]*w)
 return a+logsumexp(r+np.log(i0e(r)))-np.log(n)
def run():
 v=[]
 for k,y,s,x,z,f,j,h,J in map(json.loads,open('raw.jsonl')):
  y=np.array(y)@[1,1j]
  a,b=coeff(y,s,x),coeff(y,s,z)
  u,w=map(integrate,[a,b])
  e=integrate([(q+r)/2 for q,r in zip(a,b)])-(u+w)/2
  v.append([f,h,min(1,np.exp(w-u)),J,w-u,e,a[0]+sum(a[1].real)-u,b[0]+sum(b[1].real)-w])
 v=np.array(v)
 for flip in (0,1):
  a=v[v[:,0]==flip]
  if len(a):
   print(len(a),a.mean(0),np.median(a,0),(a[:,1:3]*a[:,3:4]).mean(0))
if __name__=='__main__':run()
