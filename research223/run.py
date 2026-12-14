from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research221/cells.py').read_text()
exec(s[:s.index('def group')]+'''
def group(t):return t[None,:]
'''+s[s.index('def score'):s.index('for k,(X,Z,U,film,S)')])
assert FR==[48,52,56,60,64]
def chart(start,t,y,q,j,r):
 n=len(t)
 ticks=np.array([i for i in FR if i>j])
 if len(ticks)==0:
  return np.zeros(n),np.eye(n),np.eye(n),0
 tau=np.r_[0,t.cumsum()]
 v=anchor['var'][r]
 lag=tau[ticks-j,None]-tau[None,1:]
 A=np.sqrt(2*d)*np.where((lag>=0)&t[None,:],(1-d*q)**np.maximum(0,lag),0)
 b=y[np.array(FR)>j,r]-start*(1-d*q)**tau[ticks-j]
 w,U=np.linalg.eigh(A@A.T)
 w=np.maximum(w,0)
 h=U.T@A
 mu=h.T@((U.T@b)/(w+v))
 c=np.sqrt(1+w/v)
 I=np.eye(n)
 left=I-h.T@(h/(v*c*(1+c))[:,None])
 right=I+h.T@(h/(v*(1+c))[:,None])
 assert abs(left@right-I).max()<1e-10
 return mu,left,right,-2*np.log(c).sum()
def change(state,z,t,j,y,forward):
 new=z.copy()
 jac=0
 for r,q in enumerate([10,19,46]):
  a,b=state[1,r,0],t[j:].copy()
  b[0]=False
  u,L,R,l=chart(a,b,y,q,j,r)
  b[0]=True
  v,M,N,m=chart(a,b,y,q,j,r)
  if not forward:u,v,L,R,M,N,l,m=v,u,M,N,L,R,m,l
  new[j:,1,r,0]=v+M@(R@(z[j:,1,r,0]-u))
  new[j:,-1,-r,0]=new[j:,1,r,0].conj()
  jac+=m-l
 return new,jac
def chain(x,z,t,y):
 rows=[]
 jac=0
 for j in [*np.where(~t)[0][::-1],-1]:
  r,a,b,c,d0=score(x,z,t,y)[0,-5:]
  p=np.logaddexp(a,-a)-b
  q=np.logaddexp(c,-c)-d0
  rows.append([j,r,p,q,jac,r+np.logaddexp(p,q)+jac])
  if j<0:break
  X=x.copy()
  for k in range(j):
   if t[k]:X+=d*mix_front(X)[0]+np.sqrt(2*d)*z[k]
  zz,ld=change(X[0],z,t,j,y,True)
  check,val=change(X[0],zz,t,j,y,False)
  assert abs(z-check).max()<1e-10 and abs(val+ld)<1e-10
  jac+=ld+(dot(z,z).sum()-dot(zz,zz).sum())/2
  z=zz
  t[j]=True
 return np.array(rows)
for k,(X,Z,U,film,S) in enumerate(paths):
 states,prop,flags=get(X,Z,U)
 for i in range(4):
  idx=k*4+i
  data=chain(X[i:i+1],Z[:,i],flags[:,i].copy(),anchor['y'][idx])
  np.savetxt(here/f'row{idx}.txt',data)
  w=data[:,-1]
  print(idx,w[-1]-w[0],np.diff(w).min(),flush=True)
