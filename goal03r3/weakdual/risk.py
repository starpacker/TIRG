"""Exploratory only, projection of tail cost, no risk spend."""
from weakline import *
import itertools
from scipy.special import ndtr,ndtri,betaincinv
U=np.sum(1/q)**.5
P=np.sum(1/q**2)**.5
L=np.max(((1-a)/h-K-1)/np.sqrt(q))
den=1.273
ranks=np.array([1,3,11,31])
order=np.arange(35)
xs=[.75,1.,1.25,1.5,1.75,2.,2.25,2.5,2.75,3.]
ts=np.arange(0.,5.51,.125)
grids=np.array([(t,b) for t,b in itertools.product(ts,xs) if .125<=t/b<=2.5 and abs(.35*t+1.1-b)<=.75])
def upper(co,meta,sn,raw=False):
 t,b=grids.T
 r=t[None,:]
 w0,dm,_,s=meta[:,:4].T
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
 z=(r if raw else T)[:,None,None,:]/b
 c=np.sqrt(co)
 y=0
 for k in reversed(range(35)):y=y*z+c[:,:,:,k,None]
 num=np.max(y,axis=2)**2*W[:,None,:]
 return num,R[:,None,:]
def stats(top,n,N,boost=0.):
 t,b=grids.T
 P=betaincinv(ranks[:,None],N+1-ranks[:,None],1-np.exp(-17))
 p=np.minimum(1,ndtr(ndtri(np.minimum(1,P*np.exp(b*b)))-t)*np.exp(boost))
 def cost(z):
  w=np.argsort(z.ravel());u=z.ravel()[w];v=np.minimum.accumulate(p.ravel()[w]);vv=np.r_[1,v[:-1]]
  acc=np.cumsum((u-np.r_[0.,u[:-1]])*vv)
  far=30**2*(v*3.53)**.8
  j=(acc+far).argmin()
  return acc[j],far[j],v[j],grids[w[j]%len(t)]
 return [cost(top[:,j]) for j in range(2)]
def collect(n=4096):
 tmp,fn=prepare()
 rng=np.random.default_rng(1856252);tic=time.time()
 values=[]
 for j in range(n//128):
  x,y,dx,dy=inputs(rng,128)
  co,m=fn(x,y,dx,dy)
  values.append((co,m,norm(x)))
 close(tmp,fn)
 print('runtime',time.time()-tic,flush=True)
 np.savez_compressed(here/'explore.npz',**dict(zip(['co','m','s'],[np.concatenate(a) for a in zip(*values)])))
def evaluate():
 path=here/'explore.npz'
 if not path.exists():collect()
 raw=np.load(path)
 n=len(raw['s'])
 for importance in [False,True]:
  a,b=[],[]
  for j in range(0,n,128):
   mid,base=upper(*(raw[k][j:j+128] for k in ['co','m','s']),importance)
   a.append(mid);b.append(base)
  a,b=np.concatenate(a),np.concatenate(b)
  print('raw law',importance,flush=True)
  for cap in [.0008,.002,.005,.012,.025,.05,.1,.25]:
   c=np.array([cap,cap*.25])
   Y=np.maximum(0,a-c[None,:,None]/b)
   top=np.partition(Y,-ranks,axis=0)[-ranks]
   val=stats(top,n,2**21,1.75 if importance else 0.)
   print(c,*val,flush=True)
if __name__=='__main__':evaluate()
