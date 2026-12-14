from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research316/prefix.py').read_text().split('def calc')[0])
obs=np.zeros((14,14,8),bool)
for j in range(3):obs[1,j,0]=obs[-1,-j,0]=True
Q=1+9*sum(np.minimum(x,14-x)**2 for x in np.indices(obs.shape))
def replay(dat,i,mode):
 X,W,V,E=dat
 states=np.array(X)[:,i]
 eta=np.array([e[i] for e,r in E])
 move=np.any(states[1:]!=states[:-1],axis=(1,2,3))
 index=np.cumsum(np.r_[0,move])
 sk=states[np.r_[True,move]]
 old=states[:-1]
 new=np.where(obs,states,sk[::-1][index]) if mode else states
 x=new[:-1]
 assert np.all(x[:,obs]==old[:,obs])
 e=eta.copy()
 if mode==2:
  a=(Q**2)*old;b=(Q**2)*x
  u=a/np.sqrt(dot(a,a))[:,None,None,None]-b/np.sqrt(dot(b,b))[:,None,None,None]
  c=np.divide(2*dot(u,e),dot(u,u),out=np.zeros(len(u)),where=dot(u,u)>1e-18)
  e=e-u*c[:,None,None,None]
  assert np.max(abs(dot(e,e)-dot(eta,eta)))<1e-10
 f,F,H=mix_front(x)
 y=np.where(move[:,None,None,None],new[1:],x+d*f+e)
 v=y-x-d*f
 fm,G,J=mix_front(y)
 r=x-y-d*fm
 A=H-J+(dot(v,v)-dot(r,r))/(4*d)
 with np.errstate(divide='ignore'):
  flag=np.where(move,np.minimum(0,A),np.log(-np.expm1(np.minimum(A,0))))
 L=-H[0]+(flag-dot(v,v)/(4*d)).sum()
 def weight(t,c):return np.exp(-1e-7*c.sum())*np.cosh(.01*t.sum())
 p=weight(dot(v,F)[:64],dot(F,F)[:64])
 q=weight(np.where(move,dot(r,G),dot(v,F))[48:],np.where(move,dot(G,G),dot(F,F))[48:])
 if mode==0:
  assert abs(p-W[:64,i].prod(0).mean())<1e-10
  assert abs(q-V[48:,i].prod(0).mean())<1e-10
 return L,p,q
rows=[]
for p in paths:
 dat=collect(p)
 rows.extend([[replay(dat,i,j) for j in range(3)] for i in range(4)])
data=np.array(rows)
np.save(root/'research322/data.npy',data)
from scipy.special import expit
for j in range(3):
 L=data[:,j,0]-data[:,0,0]
 w=expit(L)
 a=(data[:,:,1]-data[:,:,2])/2
 h=a[:,0]*(1-w)+a[:,j]*w
 print(j,L,h,np.mean(h*h)**.5)
