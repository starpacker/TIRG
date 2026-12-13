from pathlib import Path
import numpy as np,runpy
from itertools import product
from scipy.special import softmax
here=Path(__file__).resolve().parent
root=here.parent
def capture():
 ctx=runpy.run_path(str(root/'research020/reflect.py'))
 from parity_reference import mix_front,dot,d
 paths=[]
 for X,Z,U,film,S in ctx['paths']:
  states=[]
  for j in range(112):
   b,F,H=mix_front(X)
   y=X+d*b+np.sqrt(2*d)*Z[j]
   g,G,J=mix_front(y)
   A=H-J+(dot(y-X-d*b,y-X-d*b)-dot(X-y-d*g,X-y-d*g))/(4*d)
   flag=U[j]<np.minimum(0,A)
   states.append(np.stack([X[:,0,0,0].real,y[:,0,0,0].real,flag],axis=1))
   X=np.where(flag[:,None,None,None],y,X)
  paths.extend(np.stack(states,axis=1))
 np.save(here/'states.npy',np.array(paths))
def transform(data,splits,kind):
 x,y,t=data.T
 v=y-x
 bits=np.array(list(product([1,-1],repeat=len(splits)-1)))
 w=np.tile(v,(len(bits),1))
 for j,(a,b) in enumerate(zip(splits,splits[1:])):
  u=v[a:b]
  if kind=='all':delta=u.mean()
  if kind=='accepted':
   mask=t[a:b];delta=mask*(mask@u)/max(1,sum(mask))
  if kind=='flip':delta=u
  w[:,a:b]+=(bits[:,j,None]-1)*delta
 z=x[0]+np.cumsum(w*t,axis=1)-w*t
 assert abs(z[0]-x).max()<1e-12
 return z,z+w
def evaluate(p,x,y):
 flag=p['take']
 def val(name):
  return np.einsum('bij,ijk,bik->bi',x[:,:,None]**np.arange(7),p[name],y[:,:,None]**np.arange(7),optimize=True)
 a=val('A')
 with np.errstate(divide='ignore'):
  ref=val('L')+np.where(flag,np.minimum(0,a),np.log(-np.expm1(np.minimum(0,a))))
 R=ref.sum(1)-np.polynomial.polynomial.polyval(x[:,0],p['H'][0])
 S=val('S')
 T=np.where(flag,val('T'),S)
 L=p['V'][:,0]
 M=np.where(flag,p['V'][:,1],L)
 P=np.log(np.cosh(S[:,:64].sum(1)))-L[:64].sum()
 Q=np.log(np.cosh(T[:,48:].sum(1)))-M[48:].sum()
 return np.stack([R,P,Q],axis=1)
if __name__=='__main__':
 capture()
 states=np.load(here/'states.npy')
 old=np.load(root/'research064/weights.npz')['data'][:,0]
 for kind in ['all','accepted','flip']:
  out=[]
  for i,state in enumerate(states):
   p=np.load(root/'research027'/('movie%d.npz'%i))
   assert np.array_equal(state[:,2],p['take'])
   x,y=transform(state,[0,48,64,112],kind)
   raw=evaluate(p,x,y)
   R,P,Q=raw.T
   assert abs(R[0]-old[i,0])<1e-9
   assert abs(P[0]-np.log(np.cosh(old[i,2]))+old[i,3])<1e-12
   w=softmax(R+np.logaddexp(P,Q))
   s=np.tanh((P-Q)/2)
   K=lambda x:2*x*np.arctanh(x)
   out.append([i,1/(w@w),s[0],w@s,w@K(s),K(w@s)])
  np.savetxt(here/(kind+'.csv'),out,delimiter=',')
  print(kind,np.array(out)[:,3],np.mean(out,0))
