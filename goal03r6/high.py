from channels import *
def fields(J):
 result={}
 for i in [0,1,2]:
  others=tuple(legs[z] for z in range(4) if z!=i)
  for ell in [2,3]:
   coeff=defaultdict(lambda:np.zeros((4,3)))
   delta=np.zeros(3)
   z,weights,_=add(legs[i],ell)
   for branch,f in zip(z,weights):
    if f==0:continue
    a=tuple(branch)+others
    x=J(a)
    delta=np.maximum(delta,abs(x.sum(0)))
    coeff[sum(rad[branch])]+=f*np.vstack((x[:ell].sum(0),x[ell:]))
   print('uncontracted',i,ell,'divergence',delta,flush=True)
   result[i,ell]=coeff
 return result
def integrate(result,n):
 parts=np.zeros((2,625,3))
 x,w0=np.polynomial.legendre.leggauss(n)
 s=(.004*(np.arange(4)[:,None]+(x+1)/2)).reshape(-1,1)
 W=.002*np.tile(w0,4)
 eta=np.arange(5)*.004
 T=eta[time];rates=q[list(legs)]
 sign=np.sign(T[:,None,:]-s)
 decay=np.exp(-rates[:,None,None]*abs(T[:,None,:]-s))
 for i in range(4):
  tags=[i]+[k for k in range(4) if k!=i]
  D=abs(eta-s)
  for ell in (2,3):
   u=np.zeros((len(s),5,4,3))
   for r,v in result[min(i,2),ell].items():
    a=r+ell*q[zero]-rates[i]
    u+=(np.exp(-D*rates[i])*(-np.expm1(-a*D))/a)[:,:,None,None]*v
   parts[ell-2]+=np.einsum('s,st,ist,stic->tc',W,decay[tags[1:]].prod(0),sign[tags],u[:,time[i]],optimize=True)
 return parts
if __name__=='__main__':
 J=actual()
 coeff=fields(J)
 d=integrate(coeff,12)
 assert abs(d-integrate(coeff,8)).max()<1e-16
 np.save(here6/'uncontracted.npy',d)
 allparts=np.concatenate((np.load(here6/'channels.npy'),d))
 for name,v in rows():
  val=np.einsum('t,ktc->kc',v,allparts)/2
  print(name,'all',val[:,2],'passive/5/6',val.sum(0),'paired',(val[:,1:]-val[:,0:1]).sum(0))
