from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research316/prefix.py').read_text().split('def calc')[0])
def make(dat,i,no):
 states,W,V,E=dat
 X=np.array(states)[:-1,i]
 e=np.array([a[i] for a,b in E])
 Y=X+d*mix_front(X)[0]+e
 z=np.r_[X[0,0,0,0].real,Y[:,0,0,0].real]
 p=dict(np.load(root/f'research027/movie{no}.npz'))
 t=p['take']
 k=np.maximum.accumulate(np.r_[0,t[:-1]*np.arange(1,N)])
 j=np.arange(1,N+1)
 assert abs(z[k]-X[:,0,0,0]).max()<1e-13
 R=np.eye(N+1);R[j,k]=-(1-.0026)
 R[0,0]=np.sqrt(.002*2.6*(1-.0013))
 J=R.T@R/.002
 sols=[]
 for rev in range(2):
  a=(j>48 if rev else j<=64)
  D=np.where((t&rev)[:,None,None],p['T'],p['S'])
  L=np.zeros(N+1)
  np.add.at(L,k,D[:,1,0]*a)
  L[j]+=D[:,0,1]*a
  sols.append((L,np.linalg.solve(J,L),D[a,0,0].sum()))
 return z,p,k,j,sols,W[:64,i].prod(0).mean()/2-V[48:,i].prod(0).mean()/2
def value(data,eps,kind,fd=False):
 z,p,k,j,sols,target=data
 def fun(x):
  def eval2(c):
   return np.einsum('bi,bij,bj->b',x[k,None]**np.arange(7),c,x[j,None]**np.arange(7))
  A=eval2(p['A'])
  t=p['take']
  r=-np.expm1(A[~t])
  h=np.prod(r/(r+eps))
  log=-np.polynomial.polynomial.polyval(x[0],p['H'][0])+eval2(p['L']).sum()+np.minimum(A[t],0).sum()+np.log(r).sum()
  vec=0;div=0
  for sign0,(L,u,c) in zip([1,-1],sols):
   vec+=sign0*u*(L@x+2*c*kind)/4
   div+=sign0*(L@u)/4
  return vec,div,h,log,A,r
 v,div,h,log,A,r=fun(z)
 def deriv(C):
  return np.einsum('bi,bij,bj->b',v[k,None]*np.arange(1,7)*z[k,None]**np.arange(6),C[:,1:,:],z[j,None]**np.arange(7))+np.einsum('bi,bij,bj->b',z[k,None]**np.arange(7),C[:,:,1:],v[j,None]*np.arange(1,7)*z[j,None]**np.arange(6))
 t=p['take']
 grad=-v[0]*np.polynomial.polynomial.polyval(z[0],np.arange(1,7)*p['H'][0,1:])+deriv(p['L']).sum()
 y=deriv(p['A'])
 grad+=y[t&(A<0)].sum()-((1+eps/(r+eps))*np.exp(A[~t])*y[~t]/r).sum()
 if fd:
  e=.0001
  def f(u):
   a,b,c,d,*_=fun(u)
   return np.log(c)+d
  assert abs((f(z+e*v)-f(z-e*v))/(2*e)-grad)<2e-7
 return target+h*(div+grad)
D=[]
for k,path in enumerate(paths):
 dat=collect(path)
 for i in range(4):D.append(make(dat,i,k*4+i))
out=[]
for eps in [1e-5,.001,.01]:
 for kind in [0,1]:
  v=np.array([value(data,eps,kind,True) for data in D])
  print(eps,kind,np.mean(v*v)**.5,v)
  out.append(v)
np.save(root/'research329/result.npy',out)
