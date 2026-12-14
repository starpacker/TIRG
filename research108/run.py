from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research100/run.py').read_text().split('C=np.zeros')[0])
from parity_reference import freq
D=1-d*freq
s=np.array([1,-1,1,-1])[:,None,None,None]
sa=s.copy();sa[:2]=0
sb=s-sa
def compress(start,edges,expected):
 out=[]
 for i in range(4):
  take=np.array([t[i] for _,t in edges])
  X=start[i:i+1]
  L=M=H0=0
  r=[];e=[];xs=[X]
  for j,(a,t) in enumerate(edges):
   b,F,H=mix_front(X)
   y=a[i:i+1]
   u=y-X-d*b
   c,G,J=mix_front(y)
   A=H-J+(dot(u,u)-dot(X-y-d*c,X-y-d*c))/(4*d)
   H0+=min(A[0],0.) if take[j] else np.log(-np.expm1(A[0]))
   L+=.01*dot(u,F)[0];M+=1e-7*dot(F,F)[0]
   r.append(mask*(y-D*X))
   e.append((1-mask)*(u-d*g*sa*F))
   if take[j]:X=y
   xs.append(X)
  r=np.array(r);e=np.array(e)
  assert np.max(abs(np.array([L,M])-expected[i]))<1e-9
  def project(tensor):
   ans=np.zeros_like(tensor)
   for l,h in [(0,48),(48,52),(52,56),(56,60),(60,64)]:
    ind=np.flatnonzero(take[l:h])+l
    if not len(ind):continue
    weights=D[None,None]**np.arange(len(ind)-1,-1,-1)[:,None,None,None,None]
    ans[ind]=weights*np.sum(weights*tensor[ind],axis=0)/np.sum(weights**2,axis=0)
   return ans
  center=project(r)
  def pilot(sign):
   x=np.repeat(start[i:i+1],4,axis=0)
   pred=[]
   for j in range(64):
    b,F,H=mix_front(x)
    mu=x+d*b+d*g*sign*F
    pred.append(mask*(mu-D*x))
    if take[j]:x=mask*(D*x+center[j])+(1-mask)*mu+e[j]
   return np.array(pred)
  shift=pilot(sb)-pilot(sa)
  shift-=project(shift)
  assert np.max(abs(project(shift)))<1e-12
  x=np.repeat(start[i:i+1],4,axis=0)
  hsum=np.zeros(4);cost=np.zeros(4)
  for j in range(64):
   b,F,H=mix_front(x)
   mu=x+d*b+d*g*sb*F
   y=mask*(D*x+r[j]+shift[j])+(1-mask)*mu+e[j]
   u=y-x-d*b
   c,G,J=mix_front(y)
   A=H-J+(dot(u,u)-dot(x-y-d*c,x-y-d*c))/(4*d)
   with np.errstate(divide='ignore'):
    hsum+=np.minimum(A,0) if take[j] else np.log(-np.expm1(np.minimum(A,0)))
   if take[j]:x=y
   if j+1 in (48,52,56,60,64):assert np.max(abs(mask*(x-xs[j+1])))<1e-11
   b0=mix_front(xs[j])[0]
   u0=edges[j][0][i:i+1]-xs[j]-d*b0
   cost[:2]+=(dot(mask*u0,u0)-dot(mask*(y-mu),y-mu)[:2])/(4*d)
  out.append(np.stack([[0,1,-1,1,-1],np.r_[H0,hsum],np.r_[0,cost],np.full(5,L),np.full(5,M)],1))
 return out
src=(here.parent/'research102/run.py').read_text()
exec('for group,'+src.split('for group,')[1].split('   u,r,l,m,s=a.T')[0])
