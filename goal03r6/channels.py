"""Current by Wick order. One nonlinear insertion in either history."""
from current import *
from report import rows
def ou_current(a):
 # gamma leading three-leg and four-leg current at physical g
 def flow3(z):
  vals=np.array([.04*w(P[z[i-2]],P[z[i-1]])/q[z[i-2]]/q[z[i-1]] for i in range(3)])
  return vals-vals.sum()*q[list(z)]/sum(q[list(z)])
 def stat3(z):
  return sum(.04*w(P[z[i-2]],P[z[i-1]])/q[z[i-2]]/q[z[i-1]] for i in range(3))/sum(q[list(z)])
 if len(a)==3:return flow3(a)
 vals=np.zeros(4)
 for i,j in it.permutations(range(4),2):
  z=H[tuple(np.array(P[a[i]])+P[a[j]])]
  vals[i]+=.04*w(P[122-a[j]],P[z])/q[a[j]]*stat3([z]+[a[k] for k in range(4) if k!=i and k!=j])
 return vals-vals.sum()*q[list(a)]/sum(q[list(a)])
def actual():
 table,Y=static()
 _,J=model_current(table,Y)
 @lru_cache(None)
 def get(a):
  return np.stack([J(a[:i]+a[i+1:]) for i in range(len(a))])
 return get
def shifted(s,t,v,a,b,c):
 # exp(-a|t-u|-b|u-v|-c|u-s|) integrated between t and s
 l=np.minimum(s,t);r=np.maximum(s,t)
 out=0
 for x,y in ((l,np.clip(v,l,r)),(np.clip(v,l,r),r)):
  f=np.exp(-a*abs(t-x)-b*abs(v-x)-c*abs(s-x))
  z=(a*np.sign(t-(x+y)/2)+b*np.sign(v-(x+y)/2)+c*np.sign(s-(x+y)/2))*(y-x)
  out=out+f*(y-x)*np.expm1(z)/np.where(z==0,1,z)+np.where(z==0,f*(y-x),0)
 return out
def expansion(J,free,n):
 sample=J(legs)
 if free:sample=sample[:,None]
 width=sample.shape[1]
 pieces=np.zeros((3,len(time.T),width))
 rates=q[list(legs)]
 eta=np.arange(5)*.004
 T=eta[time]
 x,w0=np.polynomial.legendre.leggauss(n)
 s=(.004*(np.arange(4)[:,None]+(x+1)/2)).reshape(-1,1)
 W=.002*np.tile(w0,4)
 sign=np.sign(T[:,None,:]-s)
 decay=np.exp(-rates[:,None,None]*abs(T[:,None,:]-s))
 pieces[0]=np.einsum('s,st,ist,ic->tc',W,decay.prod(0),sign,sample,optimize=True)
 for i,j in it.permutations(range(4),2):
  k,l=[z for z in range(4) if z not in (i,j)]
  h=H[tuple(np.array(P[legs[i]])+P[legs[j]])]
  for ell in ([2] if free else [2,3]):
   terms=defaultdict(lambda:np.zeros((3,width)))
   if ell==2:options=[((h,),.04*w(P[122-legs[j]],P[h]))]
   else:options=[(pair,-mult*.5) for pair,mult in tuples(2,P[h])]
   for branch,f in options:
    a=branch+(legs[k],legs[l])
    flow=J(a)
    if free:flow=flow[:,None]
    coef=np.vstack((flow[:-2].sum(0),flow[-2:]))
    terms[sum(rad[b] for b in branch)]+=coef*(f/q[legs[j]])
   u=eta[None,:,None];v=eta[None,None,:]
   H1=np.zeros((len(s),5,5,3,width))
   for r,coeff in terms.items():
    kernel=shifted(s[:,:,None],u,v,rates[i],rates[j],r+(ell-1)*q[zero])
    H1+=kernel[:,:,:,None,None]*coeff
   coeff=H1[:,time[i],time[j]]
   pieces[ell-1]+=np.einsum('s,st,ist,stic->tc',W,decay[k]*decay[l],sign[[i,k,l]],coeff,optimize=True)
 return pieces
if __name__=='__main__':
 d=expansion(ou_current,True,10)
 r=np.load(root/'goal03r5/weights.npz')['stationary'][:,0]*.0004
 err=abs(d.sum(0)[:,0]-(r-r[::-1])).max()
 print('OU check',err,flush=True)
 assert err<1e-17
 J=actual()
 a=expansion(J,False,8)
 b=expansion(J,False,12)
 print('quadrature delta',abs(a-b).max())
 assert abs(a-b).max()<1e-17
 np.save(here6/'channels.npy',b)
 for name,v in rows():
  u=np.einsum('t,ktc->kc',v,b)/2
  print(name,'active components',u[:,2],'paired',(u[:,1:]-u[:,0:1]).sum(0),'passive',u[:,0].sum())
