from line import *
from scipy.special import ndtr,ndtri,betaincinv
import itertools
U=np.sum(1/q)**.5
P=np.sum(1/q**2)**.5
L=np.max(((1-a)/h-K-1)/np.sqrt(q))
ranks=np.array([1,3,7,15,31,63,127,255,511,1023])
den=1.273
N=2**22
order=np.arange(29)
xs=[0.5,1.,1.5,2.,2.25,2.5,2.75,3.]
ts=np.arange(.125,5.51,.125)
grids=np.array([(t,b) for t,b in itertools.product(ts,xs) if 0.245<=t/b<=2.25])
caps=np.array([.05,.0025])
def evalgrid(co,meta,sn,grids=grids):
 # sqrt polynomial data shape n,parity,branch,k
 n=len(co)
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
 z=T[:,None,None,:]/b
 c=np.sqrt(co)
 y=0
 for k in reversed(range(29)):y=y*z+c[:,:,:,k,None]
 num=np.max(y,axis=2)**2*W[:,None,:]
 return np.maximum(0,num-caps[None,:,None]/R[:,None,:])
def stats(top,n=N):
 y=[]
 for i,k in enumerate(ranks):
  p=betaincinv(k,n+1-k,1-np.exp(-17))
  tt,b=grids.T
  q=-ndtri(np.minimum(1,p*np.exp(b*b)))
  tail=ndtr(-q-tt)
  for j in range(2):
   y.extend((v,p,j,(t,a,k,q0)) for v,p,t,a,q0 in zip(top[i,j],tail,tt,b,q) if p<1)
 for j in range(2):
  z=sorted((v,p,k) for v,p,m,k in y if m==j)
  a=1.;s=v0=0;best=(float('inf'),)
  out=[]
  for v,p,k in z:
   s+=(v-v0)*a
   if p<a:
    out.append([v,p,k,s]);a=p
   v0=v
   price=s+8.08**2*(p*np.exp(1.5)/den)**.8
   if price<best[0]:best=price,v,p,k,s
  print('best',best)
  for y0 in np.geomspace(1e-5,1e-16,12):
   tmp=next((r for r in out if r[1]<y0),None)
   if tmp:print(tmp)
if __name__=='__main__':
 tmp,fn=prepare()
 rng=np.random.default_rng(57997189)
 tic=time.time()
 vals=[]
 for _ in range(int(sys.argv[1])):
  d=inputs(rng,128)
  co,m=fn(*d)
  vals.append(evalgrid(co,m,norm(d[0])))
 print('sec',time.time()-tic,flush=True)
 arr=np.vstack(vals)
 print('radii',len(grids),'N',len(arr))
 top=np.sort(arr,axis=0)[-ranks]
 np.savez_compressed(here/'pilot.npz',top=top)
 stats(top)
