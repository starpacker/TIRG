from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research100/run.py').read_text().split('C=np.zeros')[0])
def compress(start,edges,expected):
 X=start
 saved=[]
 for y,t in edges:
  b,F,H=mix_front(X)
  e=y-X-d*b
  saved.append((np.where(mask,y,house(F,e)),t))
  X=np.where(t[:,None,None,None],y,X)
 scores=[]
 for i in range(4):
  X=start[i:i+1]
  s=sum(r[i,0,0,0].real for r,t in saved)/(8*std)
  w=.8
  n=8
  points=w*np.arange(-n,n+1)+s-w*np.floor(s/w+.5)
  if abs(s)>=(n+.5)*w:points=np.array([s])
  j0=np.argmin(abs(points-s))
  assert abs(points[j0]-s)<1e-12
  X=np.repeat(X,len(points),axis=0)
  R=-points**2/2
  L=M=0
  for a,t in saved:
   b,F,H=mix_front(X)
   r=np.repeat(a[i:i+1],len(points),axis=0)
   r[:,0,0,0]+=(points-s)*std/8
   y=np.where(mask,r,X+d*b+house(F,r))
   e=y-X-d*b
   c,G,J=mix_front(y)
   back=X-y-d*c
   A=H-J+(dot(e,e)-dot(back,back))/(4*d)
   with np.errstate(divide='ignore'):
    flag=np.minimum(A,0) if t[i] else np.log(-np.expm1(np.minimum(A,0)))
   R=R-dot(mask*e,e)/(4*d)+flag
   L=L+.01*dot(e,F)
   M=M+1e-7*dot(F,F)
   if t[i]:X=y
  assert np.max(abs(np.array([L[j0],M[j0]])-expected[i]))<1e-9
  scores.append(np.stack([points,R,L,M,np.full(len(R),s)],1))
 return scores
for group,(X,Z,U,film,S) in enumerate(paths):
 fwd=[];rev=[]
 start=X
 for j in range(N):
  b,F,H=mix_front(X)
  e=std*Z[j]
  y=X+d*b+e
  c,G,J=mix_front(y)
  back=X-y-d*c
  A=H-J+(dot(e,e)-dot(back,back))/(4*d)
  t=U[j]<np.minimum(A,0)
  if j<64:fwd.append((y,t))
  if j>=48:rev.append((np.where(t[:,None,None,None],X,y),t))
  X=np.where(t[:,None,None,None],y,X)
 for k,(x,edges) in enumerate([(start,fwd),(X,rev[::-1])]):
  ref=np.array(S).T[:,2*k:2*k+2]*[.02,.0002]
  for i,a in enumerate(compress(x,edges,ref)):
   np.savetxt(here/f'film{4*group+i}_{k}.txt',a)
   u,r,l,m,s=a.T
   logp=np.logaddexp(l,-l)-np.log(2)-m
   print(group*4+i,k,s[0],logp[np.argmin(abs(u-s))],logsumexp(r+logp)-logsumexp(r),flush=True)
