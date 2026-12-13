from pathlib import Path
from run import *
def swap(p,state,mode):
 x,y,t=state.T
 d=y-x
 u=p['S'][:,0,1].copy();u[64:]=0
 v=np.where(t,-p['T'][:,1,0],p['S'][:,0,1]);v[:48]=0
 if mode=='unit':
  u=np.sign(u);v=np.sign(v)
 if mode=='gradient':
  def grad(key,rev):
   mat=p[key]
   # derivative of S along a common origin, evaluated at x=y=0
   l=mat[:,1,0]+mat[:,0,1]
   if rev:l=np.where(t,l,p['S'][:,1,0]+p['S'][:,0,1])
   l[:48 if rev else 0]=0
   if not rev:l[64:]=0
   return (l[::-1].cumsum()[::-1]-l)*t
  u+=grad('S',False)
  v+=grad('T',True)+t*(np.arange(112)>=48)*(p['T'][:,1,0]+p['T'][:,0,1])
 u/=np.linalg.norm(u);v/=np.linalg.norm(v)
 plus=u+v;minus=u-v
 plus/=np.linalg.norm(plus);minus/=np.linalg.norm(minus)
 assert abs(plus@minus)<1e-12
 w=np.stack([d,d-2*(d@minus)*minus,d-2*(d@plus)*plus,d-2*((d@minus)*minus+(d@plus)*plus)])
 assert max(abs(np.linalg.norm(w,axis=1)-np.linalg.norm(d)))<1e-12
 z=x[0]+np.cumsum(w*t,axis=1)-w*t
 return z,z+w
if __name__=='__main__':
 for mode in ('unit','force','gradient'):
  out=[]
  for i,state in enumerate(np.load(here/'states.npy')):
   p=np.load(root/'research027'/('movie%d.npz'%i))
   x,y=swap(p,state,mode)
   R,P,Q=evaluate(p,x,y).T
   w=softmax(R+np.logaddexp(P,Q))
   s=np.tanh((P-Q)/2)
   K=lambda x:2*x*np.arctanh(x)
   out.append([i,1/(w@w),s[0],w@s,w@K(s),K(w@s)])
  np.savetxt(here/(mode+'.csv'),out,delimiter=',')
  print(mode,np.array(out)[:,3],np.mean(out,0))
