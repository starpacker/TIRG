from pathlib import Path
import numpy as np
from scipy.special import logsumexp
here=Path(__file__).resolve().parent
root=here.parent
exec((root/'research020/reflect.py').read_text().split('sign=np.array')[0])
from parity_reference import freq
anchor=np.load(root/'out/steady/anchor.npz')
def get(X,Z,U):
 states=[X]
 prop=[]
 takes=[]
 for j in range(112):
  b,F,H=mix_front(X)
  e=np.sqrt(2*d)*Z[j]
  y=X+d*b+e
  v,_,J=mix_front(y)
  a=X-y-d*v
  take=U[j]<np.minimum(0,H-J+(dot(e,e)-dot(a,a))/(4*d))
  X=np.where(take[:,None,None,None],y,X)
  states.append(X)
  prop.append(e)
  takes.append(take)
 return np.stack(states),np.stack(prop),np.stack(takes)
def calc(st,e,t,y):
 b,F,H=mix_front(st)
 x=st[:-1]
 delta=st[1:]-x
 u=np.where(t[:,None,None,None],delta-d*b[:-1],e)
 v=np.where(t[:,None,None,None],-delta-d*b[1:],e)
 a=H[:-1]-H[1:]+(dot(u,u)-dot(v,v))/(4*d)
 if (~t).any():
  w=x[~t]+d*b[:-1][~t]+e[~t]
  m,_,J=mix_front(w)
  back=x[~t]-w-d*m
  a[~t]=H[:-1][~t]-J+(dot(e[~t],e[~t])-dot(back,back))/(4*d)
 with np.errstate(divide='ignore'):
  flags=np.where(t,np.minimum(0,a),np.log(-np.expm1(np.minimum(0,a))))
 log=-H[0]+np.sum(flags-dot(u,u)/(4*d))
 def ratio(f,z):
  s=g*dot(f,z).sum()/2
  return np.logaddexp(s,-s)-np.log(2)-g*g*d*dot(f,f).sum()/4
 p=ratio(F[:64],u[:64])
 q=ratio(F[49:],v[48:])
 film=st[(slice(48,65,4),*ix)]
 C=[-np.sum(abs(z-y)**2/anchor['var']) for z in (film,film[::-1])]
 return np.array([[log+C[0]+p,log+C[0]+q],[log+C[1]+q,log+C[1]+p]]),film,p,q
records=[]
for k,(X,Z,U,film,S) in enumerate(paths):
 states,prop,flags=get(X,Z,U)
 for i in range(4):
  j=k*4+i
  x=states[:,i]
  t=flags[:,i]
  z=prop[:,i]
  y=anchor['y'][j]
  ref,f,p,q=calc(x,z,t,y)
  assert abs(f-film[i]).max()<1e-10
  raw=g*np.array(S)[::2,i,None]*np.array([1.,-1.])-g*g*np.array(S)[1::2,i,None]/2
  assert abs(logsumexp(raw,axis=1)-np.log(2)-[p,q]).max()<1e-9
  uniq=np.concatenate([x[:1],x[1:][t]])
  c=(uniq[0]+uniq[-1]+d*freq*uniq[1:-1].sum(0))/(2+d*freq*(len(uniq)-2)) if len(uniq)>1 else x[0]
  b=c.copy()
  b[ix]=f.mean(0)
  b[-1,[0,-1,-2],0]=b[ix].conj()
  for l,center in enumerate([(x[0]+x[-1])/2,c,b]):
   r,*_=calc(2*center-x,z,t,y)
   mat=np.vstack((ref,r))
   for size in (1,2,4):
    a=logsumexp(mat[:size],axis=0)
    u=a[0]-a[1]
    records.append([j,l,size,u,u*np.tanh(u/2),*list((mat-ref[0,0]).ravel())])
 print(k,flush=True)
r=np.array(records)
np.savetxt(here/'raw.txt',r)
print(r[:,4].reshape(8,3,3).mean(0))
